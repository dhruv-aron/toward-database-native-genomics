"""Untimed database/primitive representation preparation."""
import csv
from pathlib import Path
SQLITE_SCHEMAS = {
    'samples': 'sample_id TEXT,cell_type TEXT,replicate_id TEXT,source_accession TEXT',
    'alignments': 'alignment_id TEXT,sample_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,flag INTEGER,mapq INTEGER',
    'raw_peaks': 'source_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER',
    'raw_variants': 'variant_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,ref TEXT,alt TEXT,af REAL,filter_status TEXT,af_valid INTEGER',
    'gene_tss': 'gene_id TEXT,gene_name TEXT,gene_type TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,strand TEXT',
    'chromosomes': 'chrom TEXT,length INTEGER,chrom_order INTEGER',
}

def load_genomicsqlite(prepared, database):
    import genomicsqlite as gs
    if database.exists(): raise ValueError('Refusing to replace an existing database')
    database.parent.mkdir(parents=True,exist_ok=True)
    con=gs.connect(str(database),threads=8,isolation_level=None)
    try:
        for table,schema in SQLITE_SCHEMAS.items():
            fields=[x.strip().split() for x in schema.split(',')]
            con.execute(f'CREATE TABLE {table} ({schema})')
            con.execute('BEGIN')
            with (prepared/(table+'.tsv')).open(newline='') as stream:
                reader=csv.reader(stream,delimiter='\t')
                if next(reader)!=[x[0] for x in fields]: raise ValueError('Unexpected TSV header')
                batch=[]
                for row in reader:
                    if len(row)!=len(fields): raise ValueError('Malformed TSV row')
                    values=[]
                    for (column,kind),value in zip(fields,row):
                        if value=='\\N': value=None
                        elif column=='af_valid':
                            if value.lower() not in ('true','false','1','0'): raise ValueError('Invalid af_valid')
                            value=int(value.lower() in ('true','1'))
                        elif kind=='INTEGER': value=int(value)
                        elif kind=='REAL': value=float(value)
                        values.append(value)
                    batch.append(values)
                    if len(batch)>=50000:
                        con.executemany(f'INSERT INTO {table} VALUES ({",".join("?" for _ in fields)})',batch);batch.clear()
                if batch: con.executemany(f'INSERT INTO {table} VALUES ({",".join("?" for _ in fields)})',batch)
            con.execute('COMMIT')
        for table in ['alignments','raw_variants']:
            con.executescript(gs.create_genomic_range_index_sql(con,table,'chrom','start0','end0'))
        con.executescript('CREATE UNIQUE INDEX genes_id ON gene_tss(gene_id); CREATE INDEX genes_pos ON gene_tss(chrom,start0); CREATE UNIQUE INDEX samples_id ON samples(sample_id); CREATE UNIQUE INDEX chromosomes_name ON chromosomes(chrom); ANALYZE;')
    finally: con.close()


def sirius_representation(database, directory):
    import duckdb
    directory.mkdir(parents=True,exist_ok=True)
    con=duckdb.connect(str(database),read_only=True)
    try:
        for table in ['alignments','raw_variants','gene_tss']:
            file=directory/(table+'.parquet')
            if file.exists(): raise ValueError('Refusing to replace an existing representation')
            projection='*' if table=='alignments' else 'row_number() OVER ()::BIGINT AS _row_id,*'
            sentinel=" UNION ALL SELECT -1::BIGINT,'__workflow_empty_guard','', '', '__workflow_empty_guard',0::BIGINT,1::BIGINT,'+'" if table=='gene_tss' else ''
            target="'"+str(file).replace("'","''")+"'"
            con.execute(f'COPY (SELECT {projection} FROM main.{table}{sentinel}) TO {target} (FORMAT PARQUET)')
    finally: con.close()
