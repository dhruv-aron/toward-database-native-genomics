#!/usr/bin/env python3
"""Run the paper workflow: one excluded warm-up, then five fresh invocations.

Each timer includes native process startup, analysis and final TSV output.
Shared input parsing, database loading and initial Sirius representation creation
are separate --load steps. Ordinary OS cache is retained between invocations.
"""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import statistics
import time

ROOT = Path(__file__).resolve().parent


def render(source, a, output):
    values={'PREPARED':a.prepared,'OUTPUT':output,'DATABASE':a.database,
            'REPRESENTATION':a.representation,'EXTENSION':a.extension}
    text=source.read_text()
    for name,value in values.items():
        text=text.replace('@'+name+'@',str(value))
    if re.search(r'@[A-Z_]+@',text): raise ValueError('Unresolved SQL path')
    return text


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('backend',choices=['cli','duckdb','genomicsqlite','sirius'])
    p.add_argument('--prepared',type=Path,default=Path('../../data/prepared'))
    p.add_argument('--database',type=Path,default=None)
    p.add_argument('--representation',type=Path,default=Path('../../data/sirius'))
    p.add_argument('--extension',type=Path,default=Path('../../extensions/sirius.duckdb_extension'))
    p.add_argument('--output',type=Path,default=Path('../../output'))
    p.add_argument('--duckdb',default='duckdb')
    p.add_argument('--sqlite',default='sqlite3')
    p.add_argument('--load',action='store_true',help='untimed input loading only')
    p.add_argument('--runs',type=int,default=5)
    a=p.parse_args()
    if a.runs<1: p.error('--runs must be positive')
    if a.database is None:
        a.database=Path('../../data/workflow.gsql' if a.backend=='genomicsqlite' else '../../data/workflow.duckdb')
    for name in ['prepared','database','representation','extension','output']:
        value=getattr(a,name).resolve()
        if any(x in str(value) for x in ['\n','\r',"'",'"']): p.error('paths may not contain quotes or newlines')
        setattr(a,name,value)
    if a.load:
        if a.backend=='cli': p.error('CLI needs prepared inputs, not database loading')
        if a.backend=='genomicsqlite':
            from load_inputs import load_genomicsqlite
            load_genomicsqlite(a.prepared,a.database)
        elif a.backend=='sirius':
            from load_inputs import sirius_representation
            sirius_representation(a.database,a.representation)
        else:
            if a.database.exists(): p.error('loading refuses to overwrite an existing database')
            a.database.parent.mkdir(parents=True,exist_ok=True)
            a.output.mkdir(parents=True,exist_ok=True)
            sql=render(ROOT/'duckdb/load.sql',a,a.output)
            subprocess.run([a.duckdb,str(a.database),'-bail'],input=sql.encode(),check=True)
        return
    seconds=[]
    for i in range(a.runs+1):
        label='warmup' if i==0 else f'measured-{i:02d}'
        out=a.output/a.backend/label
        out.mkdir(parents=True,exist_ok=False)
        env=os.environ.copy();sql=None
        if a.backend=='cli':
            env.update(WORKFLOW_PREPARED_DIR=str(a.prepared),WORKFLOW_OUTPUT_DIR=str(out))
            command=['bash',str(ROOT/'cli/workflow.sh'),'--execute']
        else:
            sql=render(ROOT/a.backend/'workflow.sql',a,out)
            if a.backend=='genomicsqlite':command=[a.sqlite,'-bail']
            elif a.backend=='duckdb':command=[a.duckdb,str(a.database),'-bail']
            else:
                # The published Sirius workflow uses SSD spill; create its parent.
                (out/'gpu-spill').mkdir()
                config=(ROOT/'sirius/sirius.yaml').read_text().replace('"./spill"',json.dumps(str(out/'gpu-spill')))
                (out/'sirius.yaml').write_text(config)
                env.update(SIRIUS_CONFIG_FILE=str(out/'sirius.yaml'),SIRIUS_LOG_DIR=str(out/'gpu-log'),SIRIUS_LOG_LEVEL='info')
                command=[a.duckdb,'-unsigned',str(a.database),'-bail']
        started=time.perf_counter()
        subprocess.run(command,input=sql.encode() if sql else None,stdout=subprocess.DEVNULL,env=env,check=True)
        elapsed=time.perf_counter()-started
        print(f'{label}\t{elapsed:.6f}',flush=True)
        if i: seconds.append(elapsed)
    mean=sum(seconds)/len(seconds)
    summary={'runs':len(seconds),'mean_seconds':mean}
    if len(seconds)==5:
        margin=2.7764451051977987*statistics.stdev(seconds)/(5**0.5)
        summary['confidence_interval_95_seconds']=[mean-margin,mean+margin]
    print(json.dumps(summary))


if __name__=='__main__': main()
