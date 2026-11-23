"""Derived from scripts/prepare.py; six samples and bounded sorted per-autosome VCF streaming."""
import collections
import csv
import gzip
import json
import math
import re
import subprocess
from pathlib import Path

from preparation import SCHEMAS, digest_json, path, require, sha256, write_json, write_tsv

CIGAR = re.compile(r'([1-9][0-9]*)([MIDNSHP=X])')


def open_text(p):
    with Path(p).open('rb') as source:
        compressed = source.read(2) == b'\x1f\x8b'
    return gzip.open(p, 'rt') if compressed else Path(p).open()


def interval(c, chrom, start, end):
    require(chrom in c['aliases'], 'Unmapped contig alias: '+chrom)
    chrom = c['aliases'][chrom]
    if chrom not in c['chromosomes']:
        return None
    start, end = int(start), int(end)
    require(0 <= start < end <= c['chromosome_lengths'][chrom], f'Invalid interval: {chrom}:{start}-{end}')
    return chrom, start, end


def alignment(fields):
    require(len(fields) >= 11, 'Malformed SAM record')
    flag, mapq = int(fields[1]), int(fields[4])
    require(0 <= flag <= 65535 and 0 <= mapq <= 255, 'Invalid FLAG/MAPQ')
    if flag & 4:
        return flag, mapq, None, None
    cigar = fields[5]
    parts = CIGAR.findall(cigar)
    require(''.join(n+op for n, op in parts) == cigar and parts, 'Malformed mapped CIGAR: '+cigar)
    span = sum(int(n) for n, op in parts if op in 'MDN=X')
    require(span > 0, 'Mapped alignment has no positive reference span')
    start = int(fields[3])-1
    require(start >= 0, 'Mapped alignment has invalid POS')
    return flag, mapq, start, start+span


def input_files(c):
    return [path(s[k]) for s in c['samples'] for k in ['bam', 'peaks']]+[path(v) for v in c['vcfs']]+[path(c['gtf'])]


def prep_key(c):
    return digest_json({k: c[k] for k in ['assembly', 'chromosomes', 'chromosome_lengths', 'aliases', 'samples', 'vcfs', 'gtf', 'af_tag', 'af_definition']})


def prepare(c, out, backend='both', fixture=False):
    out = Path(out)
    require(not out.exists(), 'Preparation directory already exists: '+str(out))
    files = input_files(c)
    require(all(p.is_file() for p in files), 'Missing inputs: '+', '.join(str(p) for p in files if not p.is_file()))
    require(fixture or (c.get('af_definition') and all(s.get('source_accession') for s in c['samples'])), 'Set reviewed source_accession and af_definition before real-data preparation')
    out.mkdir(parents=True)
    stats = collections.Counter()
    with (out/'genome.tsv').open('w') as f:
        for chrom in c['chromosomes']:
            f.write(f"{chrom}\t{c['chromosome_lengths'][chrom]}\n")
    write_tsv(out/'chromosomes.tsv', ['chrom', 'length', 'chrom_order'], [(ch, c['chromosome_lengths'][ch], i) for i, ch in enumerate(c['chromosomes'])])
    write_tsv(out/'samples.tsv', SCHEMAS['samples'].replace(' VARCHAR', '').split(', '), [(s['sample_id'], s['cell_type'], s['replicate_id'], s['source_accession']) for s in c['samples']])
    sql_rows = (out/'alignments.tsv').open('w') if backend in ('both', 'duckdb') else None
    writer = csv.writer(sql_rows, delimiter='\t', lineterminator='\n', quoting=csv.QUOTE_NONE) if sql_rows else None
    if writer:
        writer.writerow([x.split()[0] for x in SCHEMAS['alignments'].split(', ')])
    try:
        for sample in c['samples']:
            sid, bam = sample['sample_id'], path(sample['bam'])
            subprocess.run([c['samtools'], 'quickcheck', '-v', str(bam)], check=True)
            sam_path = out/(sid+'.sam')
            native = sam_path.open('w') if backend in ('both', 'cli') else None
            previous = None
            references = {}
            header_done = False
            source_header = []
            with (out/(sid+'.decode.stderr')).open('w') as err:
                proc = subprocess.Popen([c['samtools'], 'view', '--no-PG', '-h', str(bam)], stdout=subprocess.PIPE, stderr=err, text=True)
                try:
                    for ordinal, line in enumerate(proc.stdout, 1):
                        if line.startswith('@'):
                            source_header.append(line)
                            if line.startswith('@SQ\t'):
                                d = dict(x.split(':', 1) for x in line.rstrip().split('\t')[1:])
                                name, length = d['SN'], int(d['LN'])
                                require(name in c['aliases'], 'BAM header has unmapped alias: '+name)
                                canonical = c['aliases'][name]
                                require(canonical not in references, 'BAM aliases collide: '+canonical)
                                references[canonical] = length
                            continue
                        if not header_done:
                            for ch in c['chromosomes']:
                                require(references.get(ch) == c['chromosome_lengths'][ch], 'BAM assembly/contig length mismatch: '+ch)
                            if native:
                                native.write('@HD\tVN:1.6\tSO:coordinate\n')
                                for ch in c['chromosomes']:
                                    native.write(f"@SQ\tSN:{ch}\tLN:{c['chromosome_lengths'][ch]}\n")
                            header_done = True
                        fields = line.rstrip('\n').split('\t')
                        stats[sid+'.decoded_records'] += 1
                        if fields[2] == '*':
                            stats[sid+'.unplaced_outside_scope'] += 1
                            continue
                        require(fields[2] in c['aliases'], 'Unmapped BAM alias: '+fields[2])
                        ch = c['aliases'][fields[2]]
                        if ch not in c['chromosomes']:
                            stats[sid+'.outside_scope'] += 1
                            continue
                        flag, mapq, start, end = alignment(fields)
                        if start is not None:
                            interval(c, ch, start, end)
                        aid = sid+':'+str(ordinal)
                        if writer:
                            writer.writerow([aid, sid, ch, '\\N' if start is None else start, '\\N' if end is None else end, flag, mapq])
                        if native:
                            fields[2] = ch
                            if fields[6] not in ('=', '*'):
                                require(fields[6] in c['aliases'], 'Unmapped mate alias')
                                fields[6] = c['aliases'][fields[6]]
                                if fields[6] not in c['chromosomes']:
                                    fields[6], fields[7] = '*', '0'
                            require(not any(x.startswith('ZW:') for x in fields[11:]), 'Reserved audit tag ZW already exists')
                            fields.append('ZW:Z:'+aid)
                            native.write('\t'.join(fields)+'\n')
                        if start is not None:
                            key = c['chromosomes'].index(ch), start
                            require(previous is None or key >= previous, 'BAM is not sorted in configured chromosome order')
                            previous = key
                        stats[sid+'.scoped_records'] += 1
                    require(header_done, 'Empty BAM input')
                    require(proc.wait() == 0, 'SAMtools decoding failed')
                    (out/(sid+'.source-header.sam')).write_text(''.join(source_header))
                finally:
                    proc.stdout.close()
                    if proc.poll() is None:
                        proc.kill()
                    proc.wait()
                    if native:
                        native.close()
            if native:
                subprocess.run([c['samtools'], 'view', '--no-PG', '-@', str(c['threads']-1), '-b', '-o', str(out/(sid+'.bam')), str(sam_path)], check=True)
                sam_path.unlink()
    finally:
        if sql_rows:
            sql_rows.close()
    write_alignment_checkpoint(c,out,backend,fixture,stats)
    prepare_metadata(c,out,backend,fixture,stats,files)


def write_alignment_checkpoint(c,out,backend,fixture,stats):
    out=Path(out)
    names=['samples.tsv','chromosomes.tsv','genome.tsv']
    if backend in ('both','duckdb'):names.append('alignments.tsv')
    if backend in ('both','cli'):names += [s['sample_id']+'.bam' for s in c['samples']]
    names += [s['sample_id']+'.source-header.sam' for s in c['samples']]
    write_json(out/'alignment-checkpoint.json',{'status':'alignment_stage_complete','preparation_key':prep_key(c),
        'backend':backend,'fixture':fixture,'stats':dict(stats),'original_in_memory_alignment_counters_available':True,
        'protected_files':{name:{'bytes':(out/name).stat().st_size,'mtime_ns':(out/name).stat().st_mtime_ns} for name in names},
        'source_files':{str(p):{'bytes':p.stat().st_size,'mtime_ns':p.stat().st_mtime_ns} for p in input_files(c)}})


def resume_metadata(c,out):
    out=Path(out)
    require(not (out/'manifest.json').exists() and not (out/'workflow.duckdb').exists(),'Preparation is already complete or loaded')
    checkpoint=json.loads((out/'alignment-checkpoint.json').read_text())
    require(checkpoint['status']=='alignment_stage_complete' and checkpoint['preparation_key']==prep_key(c),'Alignment checkpoint does not match configuration')
    backend=checkpoint['backend']
    expected={'samples.tsv','chromosomes.tsv','genome.tsv'}|{s['sample_id']+'.source-header.sam' for s in c['samples']}
    if backend in ('both','duckdb'):expected.add('alignments.tsv')
    if backend in ('both','cli'):expected.update(s['sample_id']+'.bam' for s in c['samples'])
    require(set(checkpoint['protected_files'])==expected,'Incomplete alignment checkpoint')
    require(set(checkpoint['source_files'])=={str(p) for p in input_files(c)},'Input source set changed')
    def check_files():
        for name,value in checkpoint['protected_files'].items():
            p=out/name;require(p.is_file() and p.stat().st_size==value['bytes'] and p.stat().st_mtime_ns==value['mtime_ns'],'Prepared alignment file changed: '+str(p))
        for name,value in checkpoint['source_files'].items():
            p=Path(name);require(p.is_file() and p.stat().st_size==value['bytes'] and p.stat().st_mtime_ns==value['mtime_ns'],'Source file changed: '+str(p))
    check_files()
    if backend in ('both','cli'):
        subprocess.run([c['samtools'],'quickcheck','-v',*[str(out/(s['sample_id']+'.bam')) for s in c['samples']]],check=True)
    for name in ['raw_variants.tsv','variant_conflicts.tsv']:
        p=out/name
        if p.exists():
            archive=out/'recovery-archive';archive.mkdir(exist_ok=True)
            destination=archive/(name+'.previous')
            require(not destination.exists(),'Existing recovery archive: '+str(destination));p.rename(destination)
    stats=collections.Counter(checkpoint['stats'])
    prepare_metadata(c,out,backend,checkpoint['fixture'],stats,input_files(c))
    check_files()


def prepare_metadata(c,out,backend,fixture,stats,files):
    out=Path(out)
    peak_rows = []
    with (out/'raw_peaks.bed').open('w') as bed:
        for s in c['samples']:
            with open_text(path(s['peaks'])) as f:
                for n, line in enumerate(f, 1):
                    if line.startswith(('#', 'track ', 'browser ')) or not line.strip():
                        continue
                    fields = line.rstrip().split('\t')
                    require(len(fields) >= 3, 'Malformed peak record')
                    v = interval(c, *fields[:3])
                    if v:
                        ch, start, end = v
                        peak_rows.append((s['sample_id']+':'+str(n), ch, start, end))
                        bed.write(f'{ch}\t{start}\t{end}\n')
    write_tsv(out/'raw_peaks.tsv', ['source_id', 'chrom', 'start0', 'end0'], peak_rows)
    require(peak_rows, 'No valid peaks in configured chromosome scope')
    genes, gene_ids = [], set()
    with open_text(path(c['gtf'])) as f:
        for line in f:
            if line.startswith('#'):
                continue
            a = line.rstrip('\n').split('\t')
            require(len(a) == 9, 'Malformed GTF row')
            if a[2] != 'gene':
                continue
            v = interval(c, a[0], int(a[3])-1, a[4])
            if not v:
                continue
            parsed_attrs = re.findall(r'(\w+) "([^"\t\n]*)";', a[8])
            require(sum(k == 'gene_id' for k, v in parsed_attrs) == 1, 'GTF requires exactly one gene_id attribute')
            attrs = dict(parsed_attrs)
            gid = attrs.get('gene_id')
            require(gid and gid not in gene_ids, 'Missing or duplicated GTF gene_id')
            require(a[6] in ('+', '-'), 'Invalid GTF gene strand')
            gene_ids.add(gid)
            ch, start, end = v
            tss = start if a[6] == '+' else end-1
            genes.append((gid, attrs.get('gene_name', '.'), attrs.get('gene_type', attrs.get('gene_biotype', '.')), ch, tss, tss+1, a[6]))
    write_tsv(out/'gene_tss.tsv', ['gene_id', 'gene_name', 'gene_type', 'chrom', 'start0', 'end0', 'strand'], genes)
    with (out/'gene_tss.bed').open('w') as f:
        for gid, name, typ, ch, start, end, strand in genes:
            f.write(f'{ch}\t{start}\t{end}\t{gid}\t0\t{strand}\n')
    # Per-autosome VCFs are consumed in configured numeric chromosome order.
    # Only the current locus is retained for exact duplicate/conflict checking.
    # This avoids storing a genome-sized list and dictionary in Python RAM.
    af_headers=[];previous=None;seen={}
    fields=['variant_id','chrom','start0','end0','ref','alt','af','filter_status','af_valid']
    with (out/'raw_variants.tsv').open('w',newline='') as destination,(out/'variant_conflicts.tsv').open('w',newline='') as audit:
        audit_writer=csv.writer(audit,delimiter='\t',lineterminator='\n',quoting=csv.QUOTE_NONE)
        audit_writer.writerow(['chrom','pos1','ref','alt','filter_status','raw_af','policy'])
        writer=csv.writer(destination,delimiter='\t',lineterminator='\n',quoting=csv.QUOTE_NONE)
        writer.writerow(fields)
        for index,filename in enumerate(c['vcfs']):
            expected=c['chromosomes'][index];af_header=None
            with open_text(path(filename)) as source:
                for line in source:
                    if line.startswith('##INFO=<ID='+c['af_tag']+','):
                        require(af_header is None,'Duplicate AF header declaration')
                        af_header=line.strip()
                        require(re.search(r'Number=(?:A|1),',line) and 'Type=Float,' in line,'AF INFO must be Number=A/1 Type=Float')
                    if line.startswith('#'):continue
                    require(af_header is not None,'Missing AF declaration before VCF records')
                    a=line.rstrip('\n').split('\t')
                    require(len(a)>=8 and int(a[1])>=1,'Malformed VCF row/POS')
                    v=interval(c,a[0],int(a[1])-1,int(a[1]))
                    require(v is not None and v[0]==expected,'Unexpected chromosome in autosomal VCF: '+str(filename))
                    ch,start,end=v;key=(index,start)
                    require(previous is None or key>=previous,'VCF records are not sorted in configured chromosome order')
                    if key!=previous:seen={};previous=key
                    info_pairs=[x.split('=',1) for x in a[7].split(';') if '=' in x]
                    require(len(info_pairs)==len({k for k,v in info_pairs}),'Duplicate VCF INFO keys')
                    raw_af=dict(info_pairs).get(c['af_tag'],'.')
                    try:
                        af=float(raw_af);valid=math.isfinite(af) and 0<=af<=1
                    except ValueError:af,valid=None,False
                    if not valid:af=None
                    vid=f'{ch}:{start+1}:{a[3]}:{a[4]}'
                    record=(vid,ch,start,end,a[3],a[4],af,a[6],valid)
                    token=(record,raw_af)
                    if vid in seen:
                        if token in seen[vid]:
                            stats['exact_duplicate_variants_removed']+=1;continue
                        snp=(len(a[3])==len(a[4])==1 and a[3] in 'ACGT' and a[4] in 'ACGT' and a[3]!=a[4])
                        require(not snp,'Conflicting duplicate VCF key: '+vid)
                        # A non-SNP cannot pass any named analysis variant. Retain
                        # each distinct source record for the rejection audit;
                        # never choose an AF or silently remove conflicting rows.
                        stats['conflicting_non_snp_records_retained']+=1
                        audit_writer.writerow([ch,start+1,a[3],a[4],a[6],raw_af,'retained_rejected_non_snp'])
                    seen.setdefault(vid,set()).add(token)
                    writer.writerow(['\\N' if x is None else format(x,'.17g') if isinstance(x,float) else x for x in record])
                    stats[expected+'.variant_records']+=1
                    stats['variant_records']+=1
                    stats['maximum_duplicate_tracking_loci']=max(stats['maximum_duplicate_tracking_loci'],1)
                    stats['maximum_variants_at_one_locus']=max(stats['maximum_variants_at_one_locus'],len(seen))
            require(af_header is not None,'AF header missing: '+str(filename));af_headers.append(af_header)
    write_json(out/'manifest.json',{'status':'prepared','backend':backend,'fixture':fixture,'scope_policy':c['scope_policy'],
        'preparation_key':prep_key(c),'duplicate_policy':'deduplicate identical typed records/raw AF; retain distinct conflicting non-SNP source records for rejection; reject conflicting SNP keys',
        'alignment_checkpoint_sha256':sha256(out/'alignment-checkpoint.json'),'alignment_counters_available':json.loads((out/'alignment-checkpoint.json').read_text()).get('original_in_memory_alignment_counters_available',False),'af_headers':af_headers,'af_definition':c['af_definition'],'counts':dict(stats),
        'inputs':{str(p):{'bytes':p.stat().st_size,'sha256':sha256(p)} for p in files},
        'prepared_sha256':{p.name:sha256(p) for p in out.glob('*') if p.suffix in ('.tsv','.bed','.bam')}})


if __name__ == '__main__':
    import argparse
    import preparation
    parser = argparse.ArgumentParser(description='Original unfiltered, six-sample GRCh38 input parser.')
    parser.add_argument('--data', type=Path, default=Path('../../data'))
    parser.add_argument('--out', type=Path, default=Path('../../data/prepared'))
    args = parser.parse_args()
    preparation.INPUT_ROOT = args.data.resolve()
    config = json.loads((Path(__file__).resolve().parent/'datasets.json').read_text())
    prepare(config, args.out.resolve(), backend='both')
