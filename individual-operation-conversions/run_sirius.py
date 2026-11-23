#!/usr/bin/env python3
"""Condensed Sirius execution-only runner, preserving selected batching/guards.

Input adaptation, extension setup and operation-dependent GPU pinning are untimed.
Compilation is untimed; guards, metadata queries and all output chunks are timed.
Historical fingerprint certificates and run logs are intentionally not required.
"""
import argparse
import json
import os
from pathlib import Path
import re
import tempfile
from cache import warm
from native_execution import Connection
from prepare_sirius import prepare, PreparedInputs
from sirius_metadata import guarded_bounds, small
from sql_utils import split_sql

ROOT = Path(__file__).resolve().parent
COMPACT = {'annotate','cluster','complement','coverage','jaccard','merge','reldist','subtract'}
WIDE_BATCH = {'closest':500000, 'intersect':2000000, 'window':25000}
ROW_BATCH = {'flank':8000000, 'shift':4000000, 'slop':4000000}
UNSUPPORTED = {'bedtools/random','bedtools/shuffle','samtools/fixmate','samtools/merge','samtools/reset'}
DISABLED = 'compressed_materialization,in_clause,late_materialization,cte_filter_pusher,common_subplan,cte_inlining'


def quote(value):
    return "'" + str(value).replace("'", "''") + "'"


def pin(c, table, columns=None, parquet=None):
    source = quote(parquet)+',' if parquet else "format='duckdb',"
    sql = 'CALL pin_table('+source+'name='+quote(table)+",tier='gpu'"
    if columns: sql += ',cols=['+','.join(quote(x) for x in columns)+']'
    c.execute(sql+')')


def compact_guard(c, operation, records):
    tables = ['bed'] if operation in ('merge','complement','cluster','genomecov') else ['bed1','bed2']
    if operation == 'annotate': tables = ['bed','bed1','bed2']
    union = ' UNION ALL '.join('SELECT chrom,chromStart,chromEnd,_row_id FROM '+t for t in tables)
    records.append(guarded_bounds(c, 'SELECT count(*)=0 FROM ('+union+') b WHERE '
        'chrom IS NULL OR chromStart IS NULL OR chromEnd IS NULL OR chromStart<0 OR '
        'chromEnd<=chromStart OR chromEnd-chromStart>128 OR chromEnd>=268435456 OR '
        '_row_id IS NULL OR _row_id<1 OR _row_id>=268435456'))
    records.append(guarded_bounds(c, 'SELECT count(*)=0 FROM genome WHERE size>=268435456 OR size<=0 OR size IS NULL'))


def scoped_queries(c, operation, template, records):
    """Keep original row ownership; include bounding-box computation in timing."""
    upper = 11500000
    empty_b = bool(c.execute('SELECT NOT EXISTS(SELECT 1 FROM bed2 LIMIT 1)').fetchone()[0])
    columns = 'chrom,chromStart,chromEnd,_row_id' + (',score' if operation != 'closest' else '')
    union = ' UNION ALL '.join('SELECT '+columns+' FROM '+t for t in ['bed1','bed2'])
    guard = 'SELECT count(*)=0 FROM ('+union+') b WHERE chrom IS NULL OR chromStart IS NULL OR chromEnd IS NULL OR chromStart<0 OR chromEnd<=chromStart OR chromEnd-chromStart>128 OR chromEnd>=268435456 OR _row_id IS NULL OR _row_id<1 OR _row_id>'+str(upper)
    if operation != 'closest': guard += ' OR score< -2147483648 OR score>2147483647'
    records.append(guarded_bounds(c, guard))
    available = set()
    if operation == 'closest':
        presence = small(c, 'SELECT chrom,count(*)::BIGINT FROM bed2 GROUP BY chrom ORDER BY chrom', ['str','int'])
        records.append(presence); available = {row[0] for row in presence['data']}
    batch = WIDE_BATCH[operation]
    for lo in range(1, upper+1, batch):
        hi = min(lo+batch, upper+1)
        bbox = small(c, f'SELECT chrom,min(chromStart)::BIGINT,max(chromEnd)::BIGINT FROM bed1 WHERE _row_id>={lo} AND _row_id<{hi} GROUP BY chrom ORDER BY chrom', ['str','int','int'])
        records.append(bbox)
        if not bbox['data']: continue
        predicates = []
        for chrom, start, end in bbox['data']:
            condition = 'chrom='+quote(chrom)
            if operation != 'closest':
                margin = 1000 if operation == 'window' else 0
                condition += f' AND chromStart<{end+margin} AND chromEnd>{start-margin}'
            predicates.append('('+condition+')')
        sql = template.replace('__LO__',str(lo)).replace('__HI__',str(hi))
        sql = re.sub(r'\b(FROM|JOIN)\s+bed1\b',lambda m:m[1]+' _input_a',sql,flags=re.I)
        sql = re.sub(r'\b(FROM|JOIN)\s+bed2\b',lambda m:m[1]+' _input_b',sql,flags=re.I)
        inputs = f'WITH _input_a AS MATERIALIZED (SELECT * FROM bed1 WHERE _row_id>={lo} AND _row_id<{hi}), _input_b AS MATERIALIZED (SELECT * FROM bed2 WHERE '+ ' OR '.join(predicates)+'), '
        sql = sql.replace('WITH ',inputs,1)
        if operation == 'closest' and (empty_b or not any(ch in available for ch,_,_ in bbox['data'])):
            suffix = ",'.' AS b_chrom,-1::BIGINT AS b_start,-1::BIGINT AS b_end"
            if not empty_b: suffix += ",'.' AS b_name,-1::BIGINT AS b_score,'.' AS b_strand"
            sql = 'SELECT chrom,chromStart,chromEnd,name,score,strand'+suffix+f' FROM bed1 WHERE _row_id>={lo} AND _row_id<{hi} ORDER BY _row_id'
        yield sql


def sam_sort_queries(c, records):
    """Compute safe chromosome batches, then apply the measured packed sort key."""
    counts = small(c, 'WITH keys AS MATERIALIZED (SELECT CASE WHEN r.ref_order IS NULL THEN 9223372036854775807 ELSE r.ref_order END AS ref_order FROM sirius_sam_shuffled s LEFT JOIN sam_shuffled_references r USING(RNAME)) SELECT ref_order,count(*)::BIGINT AS n FROM keys GROUP BY ref_order ORDER BY ref_order', ['int','int'])
    bounds = small(c, 'SELECT min(POS),max(POS),min(_row_id),max(_row_id),min(FLAG),max(FLAG) FROM sirius_sam_shuffled', ['int']*6)
    records.extend([counts,bounds])
    lo_pos,hi_pos,lo_id,hi_id,lo_flag,hi_flag = bounds['data'][0]
    if any(k<0 or k>255 for k,n in counts['data']) or not (0<=lo_pos<=hi_pos<268435456 and 0<lo_id<=hi_id<33554432 and 0<=lo_flag<=hi_flag<=65535):
        raise ValueError('Packed sort key bounds failed')
    ranges=[]; first=last=None; size=0
    for key,n in counts['data']:
        if n>8000000: raise ValueError('One reference exceeds batch size')
        if size and size+n>8000000:
            ranges.append((first,last)); first=None; size=0
        if first is None: first=key
        last=key; size+=n
    if size: ranges.append((first,last))
    template=(ROOT/'sirius/samtools_sort_part_00.sql').read_text()
    for lo,hi in ranges:
        yield re.sub(r'r\.ref_order>=\d+ AND r\.ref_order<=\d+',f'r.ref_order>={lo} AND r.ref_order<={hi}',template)


def run(a, scratch):
    config = (ROOT/'sirius.yaml').read_text().replace('"./spill"',json.dumps(str(scratch/'spill')))
    config += '  telemetry:\n    enable_quent: false\n'
    (scratch/'sirius.yaml').write_text(config)
    os.environ.update(SIRIUS_CONFIG_FILE=str(scratch/'sirius.yaml'), SIRIUS_LOG_DIR=str(scratch/'gpu-log'), SIRIUS_LOG_LEVEL='info')
    c = Connection(a.database, unsigned=True)
    context = None
    family, operation = a.family, a.operation
    try:
        c.execute('SET temp_directory='+quote(scratch/'duckdb-spill'))
        # Preserve the distinct untimed preparation used by the selected workers.
        full_prepare = operation in COMPACT | {'map','groupby','makewindows','sort'} or (family=='samtools' and operation=='collate')
        context = prepare(c,family,operation) if full_prepare else PreparedInputs()
        if operation == 'cluster':
            context.materialize(c,'opt_weights','SELECT range::BIGINT AS child,(1::BIGINT<<range)::BIGINT AS weight FROM range(16)')
            context.materialize(c,'opt_prefix16','SELECT m.range::INTEGER AS mask,k.range::INTEGER AS child,bit_count(m.range & ((1::BIGINT<<(k.range+1))-1))::BIGINT AS n FROM range(65536) m CROSS JOIN range(16) k')
        if operation in COMPACT:
            for definition in split_sql((ROOT/'sirius/prepare_compact.sql').read_text()):
                if 'CREATE OR REPLACE TEMP MACRO' in definition: c.execute(definition)
        if operation == 'flank': context.materialize(c,'opt_sides','SELECT 0::BIGINT AS k,1::BIGINT AS side UNION ALL SELECT 0,2')
        if operation == 'multiinter':
            context.materialize(c,'opt_stream_numbers','SELECT range::BIGINT AS n FROM range(512)')
            context.materialize(c,'opt_stream_end',"SELECT '' AS label,268435455::BIGINT AS cursor,268435455::BIGINT AS successor,1::BIGINT AS is_end")
        warm([a.database])
        c.execute('LOAD '+quote(a.extension.resolve()))
        c.execute("SET sirius_log_flush_seconds=1; SET enable_duckdb_fallback=false; SET gpu_execution=true; SET disabled_optimizers="+quote(DISABLED))
        if operation in ('jaccard','reldist'):
            for table in ['bed1','bed2','genome','genome_offsets']: pin(c,table)
        elif operation=='map':
            pin(c,'bed1'); pin(c,'bed2',['_row_id','chrom','chromStart','chromEnd','score'])
        elif family=='samtools' and operation in ('collate','sort'):
            table='sirius_sam' if operation=='collate' else 'sirius_sam_shuffled'
            pin(c,table,parquet=Path(context.directory.name)/(table+'.parquet'))
        elif operation=='idxstats':
            pin(c,'sam',['RNAME','FLAG']); pin(c,'sam_references')
        elif operation in {'flank','shift','slop','igv','links','summary'}:
            pin(c,'bed'); pin(c,'genome')
        records=[]
        if family=='samtools' and operation=='collate':
            sqls=[p.read_text() for p in sorted((ROOT/'sirius').glob('samtools_collate_part_*.sql'))]
        elif family=='samtools' and operation=='sort':
            sqls=sam_sort_queries(c,records)
        else:
            text=(ROOT/'sirius'/f'{family}_{operation}.sql').read_text()
            if operation in COMPACT or operation=='genomecov': compact_guard(c,operation,records)
            if operation=='map':
                records.append(guarded_bounds(c,'SELECT count(*)=0 FROM (SELECT chrom,chromStart,chromEnd FROM bed1 UNION ALL SELECT chrom,chromStart,chromEnd FROM bed2) b WHERE chrom IS NULL OR chromStart IS NULL OR chromEnd IS NULL OR chromStart<0 OR chromEnd<=chromStart OR chromEnd-chromStart>128'))
            if operation in ROW_BATCH:
                records.append(guarded_bounds(c,'SELECT count(*)=0 FROM bed WHERE chromStart<0 OR chromEnd>=2147483547 OR score< -2147483648 OR score>2147483647'))
                records.append(guarded_bounds(c,'SELECT count(*)=0 FROM genome WHERE size<=0 OR size>2147483547'))
            if operation=='multiinter':
                orders=[]
                for table in ['bed1','bed2']:
                    r=small(c,'SELECT chrom,min(_row_id)::BIGINT,max(_row_id)::BIGINT,count(*)::BIGINT FROM '+table+' GROUP BY chrom ORDER BY min(_row_id)', ['str','int','int','int'])
                    records.append(r); orders.append([row[0] for row in r['data']])
                    if any(lo is None or lo<1 or hi>=268435455 for ch,lo,hi,n in r['data']): raise ValueError('Multiinter ID bounds failed')
                if any(not order or len(order)>255 for order in orders): raise ValueError('This stream template requires two nonempty inputs and at most 255 chromosomes')
                records.append(guarded_bounds(c,'SELECT count(*)=0 FROM (SELECT chrom,chromStart,chromEnd FROM bed1 UNION ALL SELECT chrom,chromStart,chromEnd FROM bed2) b WHERE chrom IS NULL OR chromStart IS NULL OR chromEnd IS NULL OR chromStart<0 OR chromEnd<=chromStart OR chromEnd>=268435456'))
            if operation in WIDE_BATCH:
                sqls=scoped_queries(c,operation,text,records)
            elif '__LO__' in text:
                records.append(guarded_bounds(c,'SELECT count(*)=0 FROM bed WHERE _row_id IS NULL OR _row_id<1 OR _row_id>23000000'))
                batch=ROW_BATCH[operation]
                sqls=[text.replace('__LO__',str(lo)).replace('__HI__',str(min(lo+batch,23000001))) for lo in range(1,23000001,batch)]
            else: sqls=split_sql(text)
        for sql in sqls:
            if operation=='groupby':
                record=small(c,sql,['str','int','int','int'])
                if not all(row[3]==1 for row in record['data']): raise ValueError('Groupby requires consecutive chromosome runs')
            else: record=c.run(sql)
            records.append(record)
        return {'seconds':sum(r['seconds'] for r in records),'statements':len(records)}
    finally:
        c.close()
        if context: context.close()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('family',choices=['bedtools','samtools'])
    p.add_argument('operation')
    p.add_argument('--database',type=Path,required=True)
    p.add_argument('--extension',type=Path,required=True)
    p.add_argument('--scratch',type=Path,default=Path('/dev/shm'),help='RAM-backed spill, as in individual GPU runs')
    a=p.parse_args()
    if a.family+'/'+a.operation in UNSUPPORTED: p.error('unsupported by the benchmarked Sirius version')
    if not (ROOT/'sirius'/f'{a.family}_{a.operation}.sql').exists() and not (a.family=='samtools' and a.operation in ('sort','collate')): p.error('unknown operation')
    a.database=a.database.resolve()
    with tempfile.TemporaryDirectory(prefix='sirius-',dir=a.scratch) as tmp:
        previous=tempfile.tempdir; tempfile.tempdir=tmp
        try: result=run(a,Path(tmp))
        finally: tempfile.tempdir=previous
    print(json.dumps(result))


if __name__=='__main__': main()
