#!/usr/bin/env python3
"""Step C tracking study. Status never launches work."""
from __future__ import annotations
import argparse
import fcntl
import hashlib
import importlib
import json
import math
import os
import signal
import shutil
import socket
import subprocess
import sys
import time
import traceback
import tempfile
import zipfile
from datetime import datetime, timezone
from pathlib import Path

PACK=Path(__file__).resolve().parent
sys.path.insert(0,str(PACK))
sys.path.insert(0,str(PACK/'vendor'))
from analysis.calibration import (PARAMS,LAYERS,digest,read_table,write_table,
    prepare_medians,check_curve,install_private_database)

def now(): return datetime.now(timezone.utc).isoformat(timespec='seconds')
def read(path): return json.loads(Path(path).read_text())
def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    os.replace(tmp,path)
def require(condition,message):
    if not condition: raise RuntimeError(message)
def package_identity():
    h=hashlib.sha256()
    for p in sorted(PACK.rglob('*')):
        if p.is_file() and p.suffix in ('.py','.java','.json','.sh','.jar') and '__pycache__' not in p.parts:
            h.update(str(p.relative_to(PACK)).encode());h.update(bytes.fromhex(digest(p)))
    return h.hexdigest()

class Study:
    def __init__(self,config,config_path):
        self.c=config;self.config_path=config_path
        self.root=Path(config['run_root']).resolve()
        self.work=(self.root/config['work_directory']).resolve()
        self.repo=(self.root/config['repository']).resolve()
        self.runtime=(self.repo/config.get('runtime_subdirectory','coatjava')).resolve()
        self.state=self.work/'state.json';self.log_path=self.work/'worker.log'
        self.lock_fd=None
        self.key=hashlib.sha256((package_identity()+json.dumps(config,sort_keys=True)).encode()).hexdigest()
    def log(self,message):
        line=f'{now()}  {message}'
        print(line,flush=True)
        with self.log_path.open('a') as f:f.write(line+'\n')
    def update(self,**values):
        state=read(self.state) if self.state.exists() else {}
        state.update(values,updated_utc=now(),host=socket.getfqdn(),pid=os.getpid(),study_key=self.key)
        save(self.state,state)
    def run_process(self,command,out,cwd=None,env=None,accepted=(0,)):
        out=Path(out);out.parent.mkdir(parents=True,exist_ok=True)
        self.log('START '+out.stem+' | '+str(out))
        self.update(active_log=str(out))
        with out.open('w') as log:
            # A child inherits the flock descriptor. If this controller is killed,
            # the still-running child retains the lock and prevents duplicate work.
            process=subprocess.Popen([str(x) for x in command],cwd=str(cwd or self.root),
                env=env,stdout=log,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL,
                start_new_session=True,pass_fds=(() if self.lock_fd is None else (self.lock_fd,)))
            self.update(child_pid=process.pid)
            start=time.monotonic()
            try:
                while True:
                    try: code=process.wait(timeout=30);break
                    except subprocess.TimeoutExpired:
                        self.log(f'RUNNING {out.stem} | {int(time.monotonic()-start)} s')
                        self.update(child_pid=process.pid)
            except BaseException:
                if process.poll() is None:
                    os.killpg(process.pid,signal.SIGTERM)
                    try:process.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        os.killpg(process.pid,signal.SIGKILL);process.wait()
                self.update(child_pid=None)
                raise
        self.update(child_pid=None)
        self.log(f'END {out.stem} | exit={code}')
        if code not in accepted:
            detail=out.read_text(errors='replace').splitlines()
            raise RuntimeError(f'Command failed (exit {code}) in {out}\n'+'\n'.join(detail[:12]+(['...']+detail[-12:] if len(detail)>12 else [])))
        return code
    def stage(self,name,operation):
        base=self.work/'stages'/name;complete=base/'COMPLETE.json'
        self.update(status='RUNNING',phase=name)
        if complete.exists():
            old=read(complete)
            require(old['study_key']==self.key,f'Completed {name} belongs to different code/config; use a new work_directory')
            folder=Path(old['attempt'])
            for rel,sha in old['files'].items():
                p=folder/rel
                require(p.is_file() and digest(p)==sha,f'Completed checkpoint changed: {p}')
            self.log('VERIFIED completed checkpoint '+name)
            return folder
        base.mkdir(parents=True,exist_ok=True)
        existing=[p for p in base.glob('attempt_*') if p.is_dir()]
        number=max([int(p.name.split('_')[-1]) for p in existing]+[0])+1
        folder=base/f'attempt_{number:03d}';folder.mkdir()
        if existing:self.log('PRESERVED interrupted attempt(s) for '+name+'; restarting this stage from its beginning')
        operation(folder)
        files={str(p.relative_to(folder)):digest(p) for p in folder.rglob('*') if p.is_file()}
        require(bool(files),'Stage created no verified output: '+name)
        save(complete,dict(study_key=self.key,attempt=str(folder),files=files,completed_utc=now()))
        self.log('CHECKPOINT COMPLETE '+name)
        return folder
    def validate_external_pins(self):
        """Read and hash external dependencies on EVERY run/resume."""
        require(self.root.is_dir(),'Farm run directory does not exist: '+str(self.root))
        identity={}
        for label in ('input','database','baseline_table'):
            item=self.c[label];path=(self.root/item['path']).resolve()
            require(path.is_file(),f'Required preserved {label} is missing: {path}. No large backup will be copied automatically.')
            got=digest(path);require(got==item['sha256'],f'{label} content differs from the expected input checksum: {path}')
            identity[label]=dict(path=str(path),sha256=got,bytes=path.stat().st_size)
        for category in ('source_hashes','runtime'):
            pins=read(PACK/'reference'/('historical_'+category+'.json'))
            if 'files' in pins:pins=pins['files']
            for rel,expected in pins.items():
                p=(self.repo if category=='source_hashes' else self.runtime)/rel
                require(p.is_file(),f'Pinned native {category} file missing: {p}')
                require(digest(p)==expected,f'Pinned native {category} differs: {p}')
            identity[category]=dict(count=len(pins),all_hashes_match=True)
        pinned=read(PACK/'reference'/'historical_runtime.json')
        actual={str(p.relative_to(self.runtime)) for group in ('clas','services','utils')
                for p in (self.runtime/'lib'/group).glob('*.jar')}
        expected={name for name in pinned if name.endswith('.jar')}
        require(actual==expected,'Runtime JAR inventory changed; unpinned JARs are not permitted')
        baseline=read_table(identity['baseline_table']['path'])
        require(all(data[9]==10 for _,data in baseline),'Baseline t2_width is not10ns on every wire')
        identity['baseline_validation']=dict(rows=len(baseline),width_ns=10,source=str(self.repo),runtime=str(self.runtime))
        return identity
    def preflight(self,out):
        for module in ('numpy','matplotlib','ccdb'):
            importlib.import_module(module)
        javac=shutil.which('javac');java=shutil.which('java')
        require(java and javac,'Java21 and javac are required in the farm environment')
        self.run_process([java,'-version'],out/'Java.log')
        identity=getattr(self,'external_identity',None) or self.validate_external_pins()
        require(shutil.disk_usage(self.work).free>max(2*1024**3,6*identity['input']['bytes']),
                'Insufficient free space for private control/recook outputs')
        shutil.copyfile(identity['database']['path'],out/'Baseline.sqlite')
        require(digest(out/'Baseline.sqlite')==identity['database']['sha256'],'Private baseline database copy differs')
        save(out/'inputs.json',identity)
        save(out/'configuration.json',self.c)
        save(out/'preflight.json',dict(status='PINNED_INPUTS_AND_RUNTIME_VERIFIED',study_key=self.key,
            source_commit=self.c['source_commit'],events=self.c['control_events'],
            old_event_map_used=False,old_results_used_for_tracking=False,reference_comparison=True,bug_fixes_applied=self.c['reconstruction_bug_fixes'],
            private_baseline_database=str(out/'Baseline.sqlite'),backup_files_required=[]))
    def jars(self):
        paths=[]
        for group in ('clas','services','utils'):
            paths.extend(sorted((self.runtime/'lib'/group).glob('*.jar')))
        require(bool(paths),'No pinned runtime jars found')
        return [str(p) for p in paths]
    def compile(self,out):
        plain=out/'plain';observed=out/'observed';plain.mkdir();observed.mkdir()
        cp=os.pathsep.join(self.jars())
        core=PACK
        corrected=core/'source/corrected'
        self.run_process([sys.executable,'-I','-B',core/'tests/native/run.py','--original',core/'source/original','--corrected',corrected,'--classpath',cp,'--out',out/'regression'],out/'Regression.log')
        tree=corrected/'reconstruction/alert/src/main/java'
        files=sorted(tree.rglob('*.java'))
        require(len(files)==66,'Wrong ALERT inventory')
        helper=list((PACK/'native').rglob('*.java'))
        require(helper,'Native Java helper sources missing')
        self.run_process(['javac','-encoding','UTF-8','-cp',cp,'-d',plain,*helper,*files,core/'tests/EnergyCheck.java'],out/'Compile_Plain.log')
        self.run_process(['java','-cp',os.pathsep.join([str(plain),cp]),'org.jlab.rec.ahdc.KalmanFilter.EnergyCheck'],out/'Energy.log')
        self.run_process(['javac','-cp',plain,'-d',plain,PACK/'tests'/'TestPath.java'],out/'Compile_Path_Test.log')
        self.run_process(['java','-cp',plain,'TestPath'],out/'Path_Test.log')
        self.run_process([sys.executable,'-B','-I',PACK/'tests'/'test_paths.py'],out/'Plot_Test.log')
        self.run_process([sys.executable,'-I','-B',PACK/'tests/check_step.py'],out/'StepC_Test.log')
        self.run_process([sys.executable,'-I','-B',PACK/'tests/check_impact.py'],out/'Impact_Test.log')
        self.run_process([sys.executable,'-I','-B',PACK/'tests/check_counts.py'],out/'Count_Test.log')
        self.run_process([sys.executable,'-I','-B',PACK/'tests/check_cohort.py'],out/'Cohort_Test.log')
        generated=out/'observer_source'
        self.run_process([sys.executable,'-E','-s','-B',PACK/'instrument.py','--source-root',corrected,
                          '--output-root',generated],out/'Instrument.log')
        source=[(generated/f.relative_to(tree)) if (generated/f.relative_to(tree)).is_file() else f for f in files]
        require(source,'Observer source instrumenter produced no files')
        self.run_process(['javac','-encoding','UTF-8','-cp',cp,'-d',observed,*helper,*source],out/'Compile_Observed.log')
        self.run_process(['java','-cp',os.pathsep.join([str(plain),cp]),
                          'org.jlab.ahdc.followup.NativeIOCheck',out/'io_contracts'],out/'IO_Contracts.log')
        save(out/'build.json',dict(status='COMPILE_PASS',plain=str(plain),observed=str(observed),
            numerical_source_changes=True,observer_equivalence_requires_live_control=True))
    def java_env(self,db):
        env=os.environ.copy();env['CCDB_CONNECTION']='sqlite:///'+str(Path(db).resolve())
        env['CLAS12DIR']=str(self.runtime);env['TZ']=self.c['calibration_timezone']
        # The recorded configuration obtains the solenoid shift from CCDB and
        # uses native zero torus shifts. Ambient shell overrides cannot alter it.
        for name in ('COAT_MAGFIELD_SOLENOIDSHIFT','COAT_MAGFIELD_TORUSXSHIFT',
                     'COAT_MAGFIELD_TORUSYSHIFT','COAT_MAGFIELD_TORUSZSHIFT'):
            env.pop(name,None)
        return env
    def native(self,command,config,out,observed=False):
        config_path=out/'request.json';save(config_path,config)
        classes=self.build/('observed' if observed else 'plain')
        cp=os.pathsep.join([str(classes),*self.jars()])
        env=self.java_env(config.get('db',self.baseline_db))
        save(out/'environment.json',{name:env.get(name) for name in
            ('CLAS12DIR','CCDB_CONNECTION','TZ','COAT_MAGFIELD_SOLENOIDSHIFT',
             'COAT_MAGFIELD_TORUSXSHIFT','COAT_MAGFIELD_TORUSYSHIFT','COAT_MAGFIELD_TORUSZSHIFT')})
        self.run_process(['java','-Duser.timezone='+self.c['calibration_timezone'],'-cp',cp,
                          'org.jlab.ahdc.followup.NativeStudy',command,config_path],out/'Native.log',
                          env=env)
    def reconstruction(self,out,loo,observer,events,db,variant,mask=0,plan=None):
        cfg={key:self.c[key] for key in ('run','variation','ahdc_timestamp','other_timestamp')}
        cfg.update(input=str((self.root/self.c['input']['path']).resolve()),
                   input_sha256=self.c['input']['sha256'],output_dir=str(out),
                   output_hipo=str(out/'Reconstructed.hipo'),events=events,loo=loo,observer=observer,
                   db=str(db),runtime_dir=str(self.runtime),variant=variant)
        if mask:cfg.update(mask=mask,plan=str(plan))
        self.native('reconstruct',cfg,out,observed=observer)
        require((out/'receipt.json').is_file(),'Native reconstruction produced no readback receipt')
        require((out/'Reconstructed.hipo').is_file(),'Verified HIPO output is missing')
        if observer:
            probe=read(out/'Native_Pair_Probe_Receipt.json')
            require(probe['probe_cases']==9*probe['parents'] and
                    probe['all_started_parent_state_checks_passed'] is True and
                    probe['original_state_preservation_failures']==0,
                    'Native copied-input pair probe did not preserve every parent or complete its case inventory')
        if variant!='candidate':
            verify_baseline_t2d(out/'effective_tables',self.root/self.c['baseline_table']['path'])
            save(out/'Baseline_Table_Control.json',dict(status='PASS',
                checked='Native effective baseline T2D against pinned baseline table; all576wire rows',
                tolerance='abs(a-b) <= max(1e-10, 1e-10*max(abs(a),abs(b)))',t2_width_ns=10))
    def compare(self,out,left,right,ignore_loo,count):
        for side in (left,right):
            receipt=read(side/"receipt.json")
            require(receipt.get("status")=="COMPLETE_VERIFIED" and receipt.get("events")==count and receipt.get("raw_output_events_reopened_and_hash_compared")==count, f"Expected {count} verified events in {side}")
        self.native('compare',dict(left=str(left/'Reconstructed.hipo'),right=str(right/'Reconstructed.hipo'),
                    output_dir=str(out),events=count,ignore_loo=ignore_loo),out)
        result=read(out/'comparison.json')
        require(result.get("events_compared")==count and result.get("ignore_loo")==ignore_loo, f"Wrong comparison scope, expected {count} events")
        require(result.get('equal') is True or result.get('status') in ('PASS','MATCH','EQUAL','COMPARE_PASS'),
                'Native control comparison did not pass')
    def baseline_readback(self,out):
        cfg={key:self.c[key] for key in ('run','variation','ahdc_timestamp','other_timestamp')}
        cfg.update(db=str(self.baseline_db),runtime_dir=str(self.runtime),output_dir=str(out))
        self.native('tables',cfg,out)
        tables=out/'effective_tables'
        verify_baseline_t2d(tables,self.root/self.c['baseline_table']['path'])
        pins=read(PACK/'reference'/'historical_tables.json')
        items=read(tables/'index.json')['tables']
        expected={key:(val['indices'],val['rows']) for key,val in pins['tables'].items()}
        for path,val in pins['geometry'].items():
            expected['GEOMETRY:'+path]=(2 if path.endswith('/layer_alignment') else 3,val['rows'])
        actual={x['engine']+':'+x['path']:(x['nindex'],x['rows']) for x in items}
        require(len(items)==len(expected) and actual==expected,'Effective table mismatch: '+str({k:(v,actual.get(k)) for k,v in expected.items() if actual.get(k)!=v}))
        self.log('PASS: native database readback, 13 requests including 8 layer and 576 wire alignment rows, baseline T2D verified')
    def execute(self):
        self.work.mkdir(parents=True,exist_ok=True)
        with (self.work/'worker.lock').open('a+') as lock:
            try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:raise RuntimeError('A worker already holds this study lock; use --status')
            self.lock_fd=lock.fileno()
            try:
                self.update(status='RUNNING',phase='starting',error=None,active_log=None,child_pid=None)
                self.log('Revalidating external input, calibration, source and complete runtime inventory')
                self.external_identity=self.validate_external_pins()
                from impact import inputs
                inputs(self.root)
                self.prepared=self.stage('01_Preflight',self.preflight)
                self.baseline_db=self.prepared/'Baseline.sqlite'
                self.build=self.stage('02_Compile',self.compile)
                self.stage('02b_Baseline_Tables',self.baseline_readback)
                def compute(label,count,ls):
                    def rec(k,loo,obs,mask=0,plan=None):
                        return self.stage(label+k,lambda p:self.reconstruction(p,loo,obs,count,self.baseline_db,k,mask,plan))
                    def equal(k,x,y,ignore=False):
                        return self.stage(label+k,lambda p:self.compare(p,x,y,ignore,count))
                    off=rec('Normal',False,False)
                    on=rec('LOO',True,False)
                    equal('NormalEquality',off,on,True)
                    obs=rec('Fixed',True,True)
                    equal('FixedEquality',on,obs)
                    def analysis(p,*args):
                        self.run_process([sys.executable,'-I','-B',PACK/'study.py',*args,p],p/'Analysis.log')
                    prep=self.stage(label+'Cohort',lambda p:analysis(p,'plan',obs))
                    self.log('Cohort '+(prep/'Cohort.json').read_text().replace('\n',' '))
                    u=read(prep/'Cohort.json')
                    require(u['records']==count,'Cohort record count mismatch')
                    if u['readiness']!='ready':
                        require(count in (24,128),'Cannot proceed after '+str(count)+' records: '+u['readiness'])
                        self.log('Expanding pilot after '+str(count)+' records: '+u['readiness'])
                        return None
                    inputs=[]
                    for l in ls:
                        name='Omit'+str(l)
                        plain=rec(name,False,False,l,prep/'plan.csv')
                        traced=rec(name+'Trace',False,True,l,prep/'plan.csv')
                        equal(name+'Equality',plain,traced)
                        inputs.append(traced)
                    return self.stage(label+'Report',lambda p:analysis(p,'report',obs,*inputs))
                for n in (24,128,512):
                    if compute('Pilot_' if n==24 else 'Pilot'+str(n)+'_',n,[11,21,41]) is not None:
                        self.log(f'Pilot passed with {n} records. Starting full sample.')
                        break
                else:raise RuntimeError('No verified pilot')
                final=compute('Full_',self.c['control_events'],[11,21,22,31,32,41,42,51])
                def impact(p):
                    self.run_process([sys.executable,'-I','-B',PACK/'impact.py',self.root,final,self.work,p],p/'Impact.log')
                paired=self.stage('Impact',impact)
                def publish(p):
                    with zipfile.ZipFile(p/'StepC_Results.zip','x',zipfile.ZIP_DEFLATED) as z:
                        for f in paired.iterdir():
                            if f.is_file():z.write(f,f.name)
                        for f in [self.build/'regression/native_validation_receipt.json',self.build/'Energy.log',PACK/'fixes/manifest.json',PACK/'fixes/combined.patch']:
                            z.write(f,'Corrections/'+f.name)
                        for f in final.iterdir():
                            if f.is_file():z.write(f,f.name)
                        z.write(self.config_path,'configuration.json')
                        for m in sorted((self.work/'stages').glob('*/COMPLETE.json')):
                            stage=m.parent.name
                            d=Path(read(m)['attempt'])
                            z.write(m,stage+'/COMPLETE.json')
                            for name in ('comparison.json','receipt.json','Baseline_Table_Control.json','plan.csv','Cohort.json','instrumentation.json','observer_source/instrumentation.json','Native_Pair_Probe_Receipt.json'):
                                if (d/name).is_file():z.write(d/name,stage+'/'+name)
                    with zipfile.ZipFile(p/'StepC_Results.zip') as z:require(z.testzip() is None,'Archive integrity failed')
                export=self.stage('Export',publish)
                for f in [export/'StepC_Results.zip',paired/'Impact.txt',final/'StepC.pdf',final/'Summary.txt']:
                    dest=self.work/f.name
                    if not dest.exists():os.link(f,dest)
                    require(digest(dest)==digest(f),'Published file differs')
                self.update(status='COMPLETE',phase='audit_only',results_zip=str(self.work/'StepC_Results.zip'),active_log=None)
                self.log('Step C complete. Read Impact.txt and Summary.txt. No calibration change.')
                return 0
            except BaseException as error:
                self.update(status='FAILED',error=str(error))
                self.log('FAILED '+str(error));raise

def compare_effective_tables(baseline,candidate,candidate_table):
    baseline=Path(baseline);candidate=Path(candidate)
    left={p.name:p for p in baseline.glob('*.tsv')};right={p.name:p for p in candidate.glob('*.tsv')}
    require(left and left.keys()==right.keys(),'Native effective table inventory differs')
    t2d=[name for name in left if 'time_to_distance_wire' in name]
    require(len(t2d)==1,'Cannot uniquely identify native effective T2D table')
    for name in left:
        if name==t2d[0]:continue
        require(left[name].read_bytes()==right[name].read_bytes(),'Unintended effective calibration change: '+name)
    expected=read_table(candidate_table);actual=read_table(right[t2d[0]])
    require(actual==expected,'Native Java effective candidate table differs from intended576rows')

def verify_baseline_t2d(folder,expected_table):
    paths=list(Path(folder).glob('*time_to_distance_wire.tsv'))
    require(len(paths)==1,'Native baseline has no unique effective T2D table')
    actual=read_table(paths[0]);expected=read_table(expected_table)
    require(len(actual)==len(expected),'Native baseline wire counts differ')
    for (ak,av),(ek,ev) in zip(actual,expected):
        require(ak==ek and all(math.isclose(a,e,rel_tol=1e-10,abs_tol=1e-10) for a,e in zip(av,ev)),
                'Native baseline calibration differs from pinned starting table at '+str(ek))
        require(av[9]==10,'Native effective baseline t2_width is not exactly10ns')

def status(c):
    work=Path(c['run_root'])/c['work_directory'];path=work/'state.json'
    print('AHDC corrected GNN Step C / no calibration fitting')
    print('Work directory:',work)
    if not path.exists():print('status: NOT_STARTED')
    else:
        s=read(path)
        for key in ('status','phase','host','pid','child_pid','updated_utc','active_log','results_zip','presentation','error'):
            if s.get(key) is not None:print(f'{key}: {s[key]}')
        lockfile=work/'worker.lock'
        if lockfile.is_file():
            with lockfile.open('r') as stream:
                try:
                    fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
                    print('Worker/child lock active: no')
                    fcntl.flock(stream,fcntl.LOCK_UN)
                except BlockingIOError:print('Worker/child lock active: yes')
        active=Path(s['active_log']) if s.get('active_log') else None
        if active is not None and active.is_file():
            with active.open('rb') as stream:
                stream.seek(0,2);size=stream.tell();stream.seek(max(0,size-65536))
                lines=stream.read().decode('utf-8',errors='replace').splitlines()
            progress=[line for line in lines if line.startswith(('EVENT ','READBACK ','COMPLETE '))]
            if progress:print('Latest native progress:',progress[-1])
    print('--status reads saved state, lock activity and the current log only; it never starts or resumes work.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,default=PACK/'configuration.json')
    modes=p.add_mutually_exclusive_group(required=True)
    modes.add_argument('--run',action='store_true');modes.add_argument('--resume',action='store_true')
    modes.add_argument('--status',action='store_true');modes.add_argument('--check',action='store_true')
    a=p.parse_args();config_path=a.config.resolve();c=read(config_path)
    if a.status:status(c);return 0
    if a.check:
        try:
            study=Study(c,config_path)
            require(sys.version_info[:2]==(3,9),'Use the isolated Python 3.9 environment')
            print('Python',sys.executable,flush=True)
            for mod in ('numpy','matplotlib','ccdb','sqlalchemy','greenlet'):
                print(mod,importlib.import_module(mod).__file__,flush=True)
            print('Sources',study.repo,'Runtime',study.runtime,sep='\n',flush=True)
            info=study.validate_external_pins()
            from impact import inputs
            inputs(study.root)
            print('PASS: input, database, source and runtime hashes, JAR inventory, 576 wires at 10 ns',flush=True)
            with tempfile.TemporaryDirectory(prefix='loo_check_',dir=PACK.parent) as tmp:
                study.work=Path(tmp)
                study.state=study.work/'state.json'
                study.log_path=study.work/'worker.log'
                for exe in ('java','javac'):
                    version=subprocess.check_output([exe,'-version'],stderr=subprocess.STDOUT,text=True)
                    print(version,flush=True)
                study.build=study.work
                previous=study.root/'Coatjava_Code_Change_Tests/AHDC_GNN_StepC_v1_work/stages/Pilot_Fixed/attempt_001'
                if previous.is_dir():
                    from study import plan
                    audit=study.work/'prior_diagnostic'
                    audit.mkdir()
                    print('Checking original V1 pilot from saved CSVs (read only)',flush=True)
                    plan(previous,audit)
                    print('V1 pilot diagnosis:',read(audit/'Cohort.json'),flush=True)
                study.compile(study.build)
                study.baseline_db=study.work/'Baseline.sqlite'
                shutil.copyfile(study.root/c['database']['path'],study.baseline_db)
                require(digest(study.baseline_db)==c['database']['sha256'],'Temporary calibration copy differs')
                study.baseline_readback(study.work/'table_check')
            print('CHECK PASS: both builds, HIPO fixture and native calibration readback passed. No study events processed.')
            return 0
        except Exception as exc:
            print('CHECK FAILED:',exc,flush=True)
            return 1
    return Study(c,config_path).execute()
if __name__=='__main__':
    try:sys.exit(main())
    except Exception:
        traceback.print_exc();sys.exit(1)
