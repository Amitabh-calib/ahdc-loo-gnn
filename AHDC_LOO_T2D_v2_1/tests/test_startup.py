import sys,unittest,json,tempfile,os
from pathlib import Path
from unittest.mock import patch
PACK=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PACK))
import driver
from analysis.calibration import *

class Startup(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)
        self.table=self.root/'Starting_10ns.tsv'
        self.header=driver.read(PACK/'reference/historical_tables.json')['tables']['AHDC:'+TABLE_PATH]['columns']
        self.body=''.join(f'1\t{l}\t{w}\t'+'\t'.join(map(str,[0,.01,0,.02,0,.03,40,5,200,10]+[0]*6))+'\n' for l,n in WIRE_COUNTS.items() for w in range(1,n+1))
        self.table.write_text('\t'.join(self.header)+'\n'+self.body)

    def test_deployed_layout_and_plain_header(self):
        c=driver.read(PACK/'configuration.json')
        c['run_root']=str(self.root)
        repo=self.root/c['repository']
        rt=repo/'coatjava'
        src='reconstruction/alert/Example.java'
        jar='lib/clas/coat-libs-14.2.4-SNAPSHOT.jar'
        for file in [repo/src,rt/jar,repo/jar]:
            file.parent.mkdir(parents=True,exist_ok=True)
            file.write_text('test only '+str(file))
        for label,file in [('input',repo/src),('database',repo/src),('baseline_table',self.table)]:
            c[label].update(path=str(file),sha256=digest(file))
        study=driver.Study(c,self.root/'config')
        pins={'historical_source_hashes.json':{src:digest(repo/src)},'historical_runtime.json':{jar:digest(rt/jar)}}
        with patch.object(driver,'read',side_effect=lambda path:pins[path.name]):
            info=study.validate_external_pins()
        self.assertEqual(info['baseline_validation']['rows'],576)
        self.assertEqual(study.jars(),[str(rt/jar)])
        self.assertEqual(study.java_env(self.table)['CLAS12DIR'],str(rt))
        write_table(self.root/'native_time_to_distance_wire.tsv',read_table(self.table))
        driver.verify_baseline_t2d(self.root,self.table)

    def test_header_formats(self):
        for prefix in ['','# ','\ufeff']:
            self.table.write_text(prefix+'\t'.join(self.header)+'\n'+self.body)
            self.assertEqual(len(read_table(self.table)),576)
        self.table.write_text(self.body)
        self.assertEqual(len(read_table(self.table)),576)

    def test_reordered_columns(self):
        h=self.header
        h[3],h[4]=h[4],h[3]
        self.table.write_text('\t'.join(h)+'\n'+self.body)
        with self.assertRaisesRegex(ValueError,'column order'):read_table(self.table)

    def test_bad_rows(self):
        for body in [self.body+self.body.splitlines()[0],self.body.split('\n',1)[1],self.body.replace('0.01','NaN',1),self.body.replace('0.01','sector',1)]:
            self.table.write_text(body)
            with self.assertRaises(ValueError):read_table(self.table)
