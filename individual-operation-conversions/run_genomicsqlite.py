#!/usr/bin/env python3
"""Execute generated GenomicSQLite SQL; emit full tabular records."""
import argparse
import json
from pathlib import Path
from runtime import Connection


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--database',default=':memory:')
    parser.add_argument('--data-dir',default='../../data')
    parser.add_argument('--seed',type=int)
    parser.add_argument('--load',choices=['bedtools','samtools'])
    parser.add_argument('--json',action='store_true')
    parser.add_argument('sql',type=Path,nargs='*')
    args=parser.parse_args();variables={}
    if args.seed is not None:variables.update(bedtools_seed=args.seed,samtools_merge_seed=args.seed)
    connection=Connection(args.database,args.data_dir,variables)
    root=Path(__file__).resolve().parent
    if args.load:
        folder=args.load
        loaders=['read_bed','read_bed1','read_bed2','read_genome','read_shuffled'] if folder=='bedtools' else ['read_sam','read_sam1','read_sam2','read_shuffled']
        for loader in loaders:connection.query((root/'genomicsqlite'/(folder+'_'+loader+'.sql')).read_text())
        if args.load=='samtools' and (Path(args.data_dir)/'fixmate.sam').exists():
            connection.query((root/'genomicsqlite/samtools_read_fixmate.sql').read_text())
    for path in args.sql:
        cursor=connection.execute(path.read_text())
        if not cursor.description:continue
        tags=next((i for i,d in enumerate(cursor.description) if d[0]=='tags'),None)
        if args.json:
            rows=[list(row) for row in cursor]
            if tags is not None:
                for row in rows:row[tags]=json.loads(row[tags])
            print(json.dumps(rows,allow_nan=False));continue
        for row in cursor:
            values=list(row)
            if tags is not None:values=values[:tags]+json.loads(values[tags])+values[tags+1:]
            print('\t'.join('' if value is None else str(value) for value in values))
    connection.close()


if __name__=='__main__':main()
