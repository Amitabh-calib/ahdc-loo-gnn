#!/usr/bin/env python3
"""Fresh checkpointed LOO-calibration follow-up. Status never launches work."""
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
        if p.is_file() and p.suffix in ('.py','.java','.json','.sh') and '__pycache__' not in p.parts:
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
            source_commit=self.c['source_commit'],events=self.c['input']['events'],
            old_event_map_used=False,old_results_used=False,bug_fixes_applied=[],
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
        helper=list((PACK/'native').rglob('*.java'))
        require(helper,'Native Java helper sources missing')
        self.run_process(['javac','-encoding','UTF-8','-cp',cp,'-d',plain,*helper],out/'Compile_Plain.log')
        generated=out/'observer_source'
        self.run_process([sys.executable,'-E','-s','-B',PACK/'instrument.py','--source-root',self.repo,
                          '--output-root',generated],out/'Instrument.log')
        source=list(generated.rglob('*.java'))
        require(source,'Observer source instrumenter produced no files')
        self.run_process(['javac','-encoding','UTF-8','-cp',cp,'-d',observed,*helper,*source],out/'Compile_Observed.log')
        self.run_process(['java','-cp',os.pathsep.join([str(plain),cp]),
                          'org.jlab.ahdc.followup.NativeIOCheck',out/'io_contracts'],out/'IO_Contracts.log')
        save(out/'build.json',dict(status='COMPILE_PASS',plain=str(plain),observed=str(observed),
            numerical_source_changes=False,observer_equivalence_requires_live_control=True))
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
    def reconstruction(self,out,loo,observer,events,db,variant):
        cfg={key:self.c[key] for key in ('run','variation','ahdc_timestamp','other_timestamp')}
        cfg.update(input=str((self.root/self.c['input']['path']).resolve()),
                   input_sha256=self.c['input']['sha256'],output_dir=str(out),
                   output_hipo=str(out/'Reconstructed.hipo'),events=events,loo=loo,observer=observer,
                   db=str(db),runtime_dir=str(self.runtime),variant=variant)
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
    def compare(self,out,left,right,ignore_loo):
        self.native('compare',dict(left=str(left/'Reconstructed.hipo'),right=str(right/'Reconstructed.hipo'),
                    output_dir=str(out),events=self.c['control_events'],ignore_loo=ignore_loo),out)
        result=read(out/'comparison.json')
        require(result.get('equal') is True or result.get('status') in ('PASS','MATCH','EQUAL','COMPARE_PASS'),
                'Native control comparison did not pass')
    def fit(self,out):
        receipt=prepare_medians(self.baseline/'loo_hits.csv',out/'Median_Points.csv',self.c['fit'])
        save(out/'Median_Receipt.json',receipt)
        cp=os.pathsep.join([str(self.build/'plain'),*self.jars()])
        code=self.run_process(['java','-cp',cp,'NativeT2DFit',out/'Median_Points.csv',
                 self.root/self.c['baseline_table']['path'],out/'Native_Fit_Status.json'],out/'Fit.log',accepted=(0,2))
        result=read(out/'Native_Fit_Status.json')
        values={};checks={};bad=[]
        if code!=0 or not result.get('all_native_fits_valid',False):
            bad.append('native helper did not accept all layer fits')
        for item in result['layers']:
            layer=int(item['layer'])
            parameters=item.get('parameters',{})
            if item.get('status')!='NATIVE_VALID_REQUIRES_CURVE_QC' or not item.get('native_fit_valid',item.get('native_isFitValid',False)):
                bad.append(str(layer)+':native fit unavailable/invalid');continue
            p=[parameters[name]['value'] for name in PARAMS]
            check=check_curve(p,self.c['fit']);checks[str(layer)]=check
            if not check['accepted']:bad.append(str(layer)+':'+','.join(check['reasons']))
            values[layer]=(p,item)
        if set(values)!=set(LAYERS):bad.append('not all eight physical layers have accepted native functions')
        save(out/'Curve_Validation.json',dict(accepted=not bad,native_exit=code,layers=checks,reasons=bad))
        # Keep the stage receipt even for rejection; the presentation can explain the failed candidate.
        if bad:
            save(out/'Candidate_Status.json',dict(status='REJECTED',reasons=bad))
            return
        rows=[]
        for key,data in read_table(self.root/self.c['baseline_table']['path']):
            p,item=values[key[1]];updated=list(data);updated[:10]=p
            objective=item['objective_at_returned_parameters_mm2']
            ndf=item['expected_NDF']
            require(ndf>0,'Nonpositive native candidate fit NDF')
            updated[15]=objective/ndf
            rows.append((key,updated))
        write_table(out/'Candidate_T2D.tsv',rows)
        save(out/'Candidate_Status.json',dict(status='ACCEPTED_FOR_PRIVATE_TEST',rows=len(rows),
            note='Finite native-valid functions; derivative sampled every0.01ns; no guaranteed tracking improvement',
            chi2ndf_column='Equal-weight residual-sum-of-squares/NDF in the legacy unused quality column; not a calibrated statistical test'))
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
    def candidate_db_stage(self,out):
        receipt=install_private_database(self.baseline_db,out/'Candidate.sqlite',self.fitted/'Candidate_T2D.tsv',self.c)
        save(out/'CCDB_Import.json',receipt)
        cfg={key:self.c[key] for key in ('run','variation','ahdc_timestamp','other_timestamp')}
        cfg.update(db=str(out/'Candidate.sqlite'),runtime_dir=str(self.runtime),output_dir=str(out))
        self.native('tables',cfg,out)
        compare_effective_tables(self.baseline/'effective_tables',out/'effective_tables',self.fitted/'Candidate_T2D.tsv')
        save(out/'Effective_Table_Control.json',dict(status='PASS',only_allowed_difference='/calibration/alert/ahdc/time_to_distance_wire'))
    def report(self,out,candidate):
        command=[sys.executable,'-E','-s','-B',PACK/'analysis'/'report.py','--baseline',self.baseline,
                 '--fit',self.fitted,'--work',self.work,'--output',out,'--configuration',self.config_path]
        if candidate is not None:command+=['--candidate',candidate]
        self.run_process(command,out/'Report.log')
        require((out/'AHDC_LOO_T2D_Final_Presentation.pdf').is_file(),'Final presentation missing')
    def export(self,out):
        zip_path=out/'AHDC_LOO_T2D_v2_1_Results.zip'
        with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6,allowZip64=True) as z:
            inventory={}
            for completed in sorted((self.work/'stages').glob('*/COMPLETE.json')):
                checkpoint=read(completed);base=Path(checkpoint['attempt']);name=completed.parent.name
                if name=='13_Export':continue
                for p in sorted(base.rglob('*')):
                    if p.is_file() and p.suffix.lower() in ('.csv','.json','.tsv','.txt','.md','.pdf','.png','.log'):
                        arc=str(Path(name)/p.relative_to(base));z.write(p,arc)
                        inventory[arc]=dict(bytes=p.stat().st_size,sha256=digest(p))
                z.write(completed,str(Path(name)/'CHECKPOINT.json'))
            z.write(self.config_path,'configuration.json')
            z.writestr('RESULTS_MANIFEST.json',json.dumps(inventory,indent=2)+'\n')
        with zipfile.ZipFile(zip_path) as z:require(z.testzip() is None,'Results ZIP integrity failed')
        save(out/'Export.json',dict(path=str(zip_path),bytes=zip_path.stat().st_size,sha256=digest(zip_path),
                                  contains_raw_hipo=False,contains_runtime=False))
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
                self.prepared=self.stage('01_Preflight',self.preflight)
                self.baseline_db=self.prepared/'Baseline.sqlite'
                self.build=self.stage('02_Compile',self.compile)
                self.stage('02b_Baseline_Tables',self.baseline_readback)
                n=self.c['control_events']
                off=self.stage('03_Control_Normal',lambda p:self.reconstruction(p,False,False,n,self.baseline_db,'control_normal'))
                on=self.stage('04_Control_LOO',lambda p:self.reconstruction(p,True,False,n,self.baseline_db,'control_loo'))
                self.stage('05_LOO_Invariance',lambda p:self.compare(p,off,on,True))
                obs=self.stage('06_Control_Observed',lambda p:self.reconstruction(p,True,True,n,self.baseline_db,'control_observed'))
                self.stage('07_Observer_Invariance',lambda p:self.compare(p,on,obs,False))
                self.baseline=self.stage('08_Fresh_Baseline_LOO',lambda p:self.reconstruction(p,True,True,self.c['input']['events'],self.baseline_db,'baseline'))
                self.fitted=self.stage('09_Native_T2D_Fit',self.fit)
                accepted=read(self.fitted/'Candidate_Status.json')['status']=='ACCEPTED_FOR_PRIVATE_TEST'
                self.candidate=None
                if accepted:
                    db_stage=self.stage('10_Private_Candidate_CCDB',self.candidate_db_stage)
                    self.candidate=self.stage('11_Normal_Candidate',lambda p:self.reconstruction(p,False,True,self.c['input']['events'],db_stage/'Candidate.sqlite','candidate'))
                self.presentation=self.stage('12_Presentation',lambda p:self.report(p,self.candidate))
                export=self.stage('13_Export',self.export)
                published=self.work/'Results';published.mkdir(exist_ok=True)
                published_files=[]
                for source in (export/'AHDC_LOO_T2D_v2_1_Results.zip',self.presentation/'AHDC_LOO_T2D_Final_Presentation.pdf'):
                    destination=published/source.name
                    if destination.exists():require(digest(destination)==digest(source),'Published result differs: '+str(destination))
                    else:os.link(source,destination)
                    published_files.append(destination)
                self.update(status='COMPLETE' if accepted else 'CANDIDATE_REJECTED',phase='export_complete',
                    results_zip=str(published_files[0]),presentation=str(published_files[1]),active_log=None)
                self.log('COMPLETE: normal-old/new comparison' if accepted else 'CANDIDATE REJECTED: diagnostic presentation exported; no candidate recook launched')
                return 0 if accepted else 2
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
    print('AHDC LOO T2D follow-up / fresh recorded-sample study')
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
            print('PASS: input, database, source and runtime hashes, JAR inventory, 576 wires at 10 ns',flush=True)
            with tempfile.TemporaryDirectory(prefix='loo_check_',dir=PACK.parent) as tmp:
                study.work=Path(tmp)
                study.state=study.work/'state.json'
                study.log_path=study.work/'worker.log'
                for exe in ('java','javac'):
                    version=subprocess.check_output([exe,'-version'],stderr=subprocess.STDOUT,text=True)
                    print(version,flush=True)
                study.build=study.work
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
