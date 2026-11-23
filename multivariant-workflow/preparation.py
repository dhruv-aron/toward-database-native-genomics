"""Input schemas and small helpers for the unchanged genomic parsers."""
import csv
import hashlib
import json
from pathlib import Path
INPUT_ROOT = Path('../../data')
SCHEMAS = {
    'samples': 'sample_id TEXT,cell_type TEXT,replicate_id TEXT,source_accession TEXT',
    'alignments': 'alignment_id TEXT,sample_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,flag INTEGER,mapq INTEGER',
    'raw_peaks': 'source_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER',
    'raw_variants': 'variant_id TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,ref TEXT,alt TEXT,af REAL,filter_status TEXT,af_valid INTEGER',
    'gene_tss': 'gene_id TEXT,gene_name TEXT,gene_type TEXT,chrom TEXT,start0 INTEGER,end0 INTEGER,strand TEXT',
    'chromosomes': 'chrom TEXT,length INTEGER,chrom_order INTEGER',
}
SCHEMAS = {name:', '.join(field.strip().replace(' TEXT',' VARCHAR') for field in schema.split(',')) for name,schema in SCHEMAS.items()}
def require(condition, message):
    if not condition: raise ValueError(message)
def path(value):
    value = Path(value)
    return value if value.is_absolute() else INPUT_ROOT/value
def sha256(filename):
    h=hashlib.sha256()
    with Path(filename).open('rb') as source:
        while chunk:=source.read(8*1024*1024): h.update(chunk)
    return h.hexdigest()
def digest_json(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True).encode()).hexdigest()
def write_json(filename, value):
    Path(filename).write_text(json.dumps(value,indent=2)+'\n')
def write_tsv(filename, header, values):
    with Path(filename).open('w',newline='') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n',quoting=csv.QUOTE_NONE)
        writer.writerow(header)
        for row in values:
            writer.writerow(['\\N' if x is None else format(x,'.17g') if isinstance(x,float) else x for x in row])
