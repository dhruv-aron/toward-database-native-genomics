"""GenomicSQLite connection, lossless loaders, and small compatibility functions.

Operation algorithms live in SQL. No helper invokes bedtools or samtools.
"""
from array import array
import ctypes
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import struct
import sys
import time

ROOT=Path(__file__).resolve().parent
import genomicsqlite as extension

BED_FIELDS=['chrom','chromStart','chromEnd','name','score','strand']
SAM_FIELDS=['QNAME','FLAG','RNAME','POS','MAPQ','CIGAR','RNEXT','PNEXT','TLEN','SEQ','QUAL','tags']
CIGAR=re.compile(r'([0-9]+)([MIDNSHP=X])')
LIBC=ctypes.CDLL(None)
LIBC.snprintf.restype=ctypes.c_int


def dumps(value):return json.dumps(value,separators=(',',':'))
def f32(value):return struct.unpack('f',struct.pack('f',float(value)))[0]
def divide(a,b):
    if not b:return math.nan if not a else math.copysign(math.inf,a)
    return float(a)/float(b)
def f32_div(a,b):return f32(divide(f32(a),f32(b)))
def cprintf(fmt,value):
    if value is None:value=math.nan
    if not re.fullmatch(r'%\.[0-9]{1,2}[fg]',fmt):raise ValueError('Unsupported printf format')
    buf=ctypes.create_string_buffer(256)
    n=LIBC.snprintf(buf,ctypes.c_size_t(len(buf)),fmt.encode(),ctypes.c_double(value))
    if n<0 or n>=len(buf):raise ValueError('Numeric output too long')
    return buf.value.decode()
def cigar_span(cigar):return max(1,sum(int(n) for n,op in CIGAR.findall(cigar) if op in 'MDN=X'))
def tag_value(tags,key):
    return next((tag[5:] for tag in json.loads(tags) if tag[:2]==key),None)
def tags_edit(tags,remove,append):
    omitted=set(json.loads(remove));extra=[x for x in json.loads(append) if x is not None]
    return dumps([x for x in json.loads(tags) if x[:2] not in omitted]+extra)
def revcomp(seq):return seq.upper().translate(str.maketrans('=ACMGRSVTWYHKDBN','=TGKCYSBAWRDMHVN'))[::-1]
def header_value(line,key):return next((x[len(key)+1:] for x in line.split('\t')[1:] if x.startswith(key+':')),None)
def header_edit(line,new_id,parent):
    kind=line[1:3]
    return '\t'.join('ID:'+new_id if x.startswith('ID:') else
                     ('PG:' if kind=='RG' else 'PP:')+parent
                     if parent is not None and x.startswith('PG:' if kind=='RG' else 'PP:') else x
                     for x in line.split('\t'))
def midpoint32(a,b):
    total=(int(a)+int(b)) & 0xffffffff
    if total>=0x80000000:total-=0x100000000
    return total//2 if total>=0 else -((-total)//2)
def merge_candidate(state,seen,kind,old,retry):
    seen=set(json.loads(seen));rename=retry or kind+':'+old in seen
    state=(25214903917*state+11)&((1<<48)-1) if rename else state
    candidate=old+'-'+format(state>>17,'X') if rename else old
    return dumps({'rng':state,'candidate':candidate,'collision':int(kind+':'+candidate in seen)})


def sanitize(flag,ref,pos,mapq,cigar,tags,rlen):
    if ref=='*' or pos==0 or (not(flag&4) and rlen is not None and pos-1>=rlen):
        if not(flag&4) and rlen is not None and pos-1>=rlen:ref='*';pos=0
        flag|=4
    if ref=='*':pos=0
    if not(flag&4) and pos>0 and rlen is not None and pos-1+cigar_span(cigar)>rlen:
        tokens=CIGAR.findall(cigar);before=0
        for i,(ns,op) in enumerate(tokens):
            n=int(ns);refn=n if op in 'MDN=X' else 0
            if pos-1+before+refn>rlen:
                remaining=rlen-(pos-1+before)
                if remaining==0:flag=(flag|4)&~2
                else:
                    soft=n-remaining+sum(int(n) for n,o in tokens[i+1:] if o!='H')
                    cigar=''.join(n+o for n,o in tokens[:i])+str(remaining)+op+str(soft)+'S'+''.join(n+o for n,o in tokens[i+1:] if o=='H')
                break
            before+=refn
    if flag&4:
        mapq=0;cigar='*';tags=tags_edit(tags,dumps(['NM','MD','CG','SM']),'[]')
    return dumps({'FLAG':flag,'RNAME':ref,'POS':pos,'MAPQ':mapq,'CIGAR':cigar,'tags':json.loads(tags)})


class MT64:
    def __init__(self,seed):
        seed=int(seed)&0xffffffff
        if seed>=1<<31:seed-=1<<32
        self.state=[seed&((1<<64)-1)]
        for i in range(1,312):self.state.append((6364136223846793005*(self.state[-1]^(self.state[-1]>>62))+i)&((1<<64)-1))
        self.position=312;self.words=array('Q',[0])
    def word(self,index):
        if index<1:raise ValueError('RNG draw indices start at one')
        while len(self.words)<=index:
            if self.position==312:
                for i in range(312):
                    x=(self.state[i]&0xffffffff80000000)|(self.state[(i+1)%312]&0x7fffffff)
                    self.state[i]=self.state[(i+156)%312]^(x>>1)^(0xb5026f5aa96619e9 if x&1 else 0)
                self.position=0
            x=self.state[self.position];self.position+=1
            x^=(x>>29)&0x5555555555555555
            x^=(x<<17)&0x71d67fffeda60000
            x^=(x<<37)&0xfff7eee000000000
            x^=x>>43
            self.words.append(x)
        return self.words[index]


class Connection:
    def __init__(self,database=':memory:',data_dir='.',variables=None):
        self.data_dir=Path(data_dir).resolve();self.variables=dict(variables or {});self.engines={}
        self.default_seed=int(time.time())+os.getpid()
        self.db=extension.connect(str(database),isolation_level=None)
        functions={'gs_f32':(1,f32),'gs_f32_div':(2,f32_div),'gs_div':(2,divide),
                   'gs_printf':(2,cprintf),'gs_cigar_span':(1,cigar_span),'gs_tags_edit':(3,tags_edit),
                   'gs_tag':(2,tag_value),'gs_revcomp':(1,revcomp),'gs_reverse':(1,lambda x:x[::-1]),
                   'gs_header':(2,header_value),'gs_header_edit':(3,header_edit),
                   'gs_midpoint32':(2,midpoint32),'gs_merge_candidate':(5,merge_candidate),
                   'gs_contains':(2,lambda arr,x:int(x in json.loads(arr))),
                   'gs_least':(2,lambda a,b:min(x for x in [a,b] if x is not None)),
                   'gs_sanitize':(7,sanitize),'gs_var':(1,lambda key:self.variables.get(key)),
                   'gs_default_seed':(0,lambda:self.default_seed),'gs_rand_range':(3,self.rand_range),
                   'gs_bin':(2,self.bin),'gs_require':(2,self.require)}
        for name,(arity,fn) in functions.items():self.db.create_function(name,arity,fn,deterministic=True)
        for name,arity,fn in [('gs_load_bed',2,self.load_bed),('gs_load_sam',2,self.load_sam),
                              ('gs_load_genome',1,self.load_genome),('gs_gri',1,self.index)]:
            self.db.create_function(name,arity,fn)
        sqlite3.enable_callback_tracebacks(True)
    def close(self):self.db.close()
    def require(self,condition,message):
        if not condition:raise ValueError(message)
        return 1
    def rand_range(self,seed,index,limit):
        if limit is None or limit<=0:raise ValueError('RNG range must be positive')
        seed=int(seed)&0xffffffff
        engine=self.engines.setdefault(seed,MT64(seed)) if seed not in self.engines else self.engines[seed]
        value=engine.word(int(index));maximum=(1<<64)-1
        return value%limit if value<maximum-maximum%limit else None
    @staticmethod
    def bin(start,end):
        for shift,offset in [(14,299503),(17,37359),(20,4681),(23,585),(26,73),(29,9),(32,1),(35,0)]:
            if start>>shift==(end-1)>>shift:return offset+(start>>shift)
        raise ValueError('annotate: interval exceeds native binning range')
    def index(self,table):
        if not re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',table):raise ValueError('Invalid table name')
        ddl=extension.create_genomic_range_index_sql(self.db,table,'chrom','chromStart','chromEnd')
        for statement in statements(ddl):self.db.execute(statement)
        self.db.execute(f'CREATE INDEX {table}__start ON {table}(chrom,chromStart,_row_id)')
        self.db.execute(f'CREATE INDEX {table}__end ON {table}(chrom,chromEnd,_row_id)')
        return 1
    def load_bed(self,table,filename):
        if table not in ['bed','bed1','bed2','bed_shuffled']:raise ValueError('Unknown BED table')
        self.db.execute(f'DROP TABLE IF EXISTS {table}')
        self.db.execute(f'CREATE TABLE {table}(_row_id INTEGER PRIMARY KEY,chrom TEXT,chromStart INTEGER,chromEnd INTEGER,name TEXT,score INTEGER,strand TEXT)')
        def rows():
            with (self.data_dir/filename).open() as stream:
                for i,line in enumerate(stream,1):
                    row=line.rstrip('\r\n').split('\t')
                    if len(row)!=6:raise ValueError('Expected numeric-score BED6')
                    row[1]=int(row[1]);row[2]=int(row[2]);row[4]=int(row[4])
                    if row[1]<0 or row[2]<=row[1]:raise ValueError('Expected BED6 with nonnegative start and positive length')
                    if row[2]>1<<60:raise ValueError('Indexed BED coordinates must not exceed the GenomicSQLite 2^60 limit')
                    yield (i,*row)
        self.db.execute('SAVEPOINT bed_load')
        try:
            self.db.executemany(f'INSERT INTO {table} VALUES (?,?,?,?,?,?,?)',rows());self.index(table)
            self.db.execute('RELEASE bed_load')
        except Exception:
            self.db.execute('ROLLBACK TO bed_load');self.db.execute('RELEASE bed_load');raise
        return self.db.execute(f'SELECT count(*) FROM {table}').fetchone()[0]
    def load_genome(self,filename):
        self.db.execute('DROP TABLE IF EXISTS genome')
        self.db.execute('CREATE TABLE genome(_row_id INTEGER PRIMARY KEY,chrom TEXT UNIQUE,size INTEGER CHECK(size>0))')
        with (self.data_dir/filename).open() as stream:
            self.db.executemany('INSERT INTO genome VALUES (?,?,?)',((i,(parts:=line.rstrip('\r\n').split('\t'))[0],int(parts[1])) for i,line in enumerate(stream,1)))
        for table in ['bed','bed1','bed2']:
            if self.db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",(table,)).fetchone():
                self.require(not self.db.execute(f'SELECT 1 FROM {table} b LEFT JOIN genome g USING(chrom) WHERE g.chrom IS NULL OR b.chromEnd>g.size LIMIT 1').fetchone(),'BED interval outside genome bounds')
        return self.db.execute('SELECT count(*) FROM genome').fetchone()[0]
    def load_sam(self,table,filename):
        if table not in ['sam','sam1','sam2','sam_shuffled','sam_fixmate']:raise ValueError('Unknown SAM table')
        for name in [table,table+'_header',table+'_references']:self.db.execute(f'DROP TABLE IF EXISTS {name}')
        self.db.execute(f'CREATE TABLE {table}(_row_id INTEGER PRIMARY KEY,QNAME TEXT,FLAG INTEGER,RNAME TEXT,POS INTEGER,MAPQ INTEGER,CIGAR TEXT,RNEXT TEXT,PNEXT INTEGER,TLEN INTEGER,SEQ TEXT,QUAL TEXT,tags TEXT)')
        self.db.execute(f'CREATE TABLE {table}_header(_row_id INTEGER PRIMARY KEY,line TEXT)')
        self.db.execute(f'CREATE TABLE {table}_references(RNAME TEXT PRIMARY KEY,sequence_length INTEGER,ref_order INTEGER)')
        self.db.execute('SAVEPOINT sam_load')
        try:
            def rows():
                ref_order=0
                with (self.data_dir/filename).open() as stream:
                    for i,line in enumerate(stream,1):
                        line=line.rstrip('\r\n')
                        if line.startswith('@'):
                            self.db.execute(f'INSERT INTO {table}_header VALUES (?,?)',(i,line))
                            if line.startswith('@SQ\t'):
                                ref_order+=1;self.db.execute(f'INSERT INTO {table}_references VALUES (?,?,?)',(header_value(line,'SN'),int(header_value(line,'LN')),ref_order))
                            continue
                        fields=line.split('\t')
                        if len(fields)<11:raise ValueError('Expected valid SAM record')
                        for j in [1,3,4,7,8]:fields[j]=int(fields[j])
                        yield (i,*fields[:11],dumps(fields[11:]))
            self.db.executemany(f'INSERT INTO {table} VALUES ({",".join("?" for _ in range(13))})',rows())
            self.db.execute(f'CREATE INDEX {table}__name ON {table}(QNAME,_row_id)')
            self.db.execute('RELEASE sam_load')
        except Exception:
            self.db.execute('ROLLBACK TO sam_load');self.db.execute('RELEASE sam_load');raise
        return self.db.execute(f'SELECT count(*) FROM {table}').fetchone()[0]
    def execute(self,text):
        if '-- @fixmate-input' in text:
            source=self.variables.get('fixmate_input')
            if source is None:source='sam_fixmate' if self.db.execute("SELECT 1 FROM sqlite_master WHERE name='sam_fixmate'").fetchone() else 'sam'
            if source not in ['sam','sam_fixmate']:raise ValueError('Unknown fixmate input')
            if source=='sam_fixmate':
                for name in ['sam_header','sam_references','sam']:
                    text=re.sub(r'\b'+name+r'\b',name.replace('sam','sam_fixmate',1),text)
        # SQLite cannot bind a dynamically changing SELECT column count. Select
        # the native closest-empty-B schema before binding that final statement.
        if '-- @closest-empty-b' in text and not self.db.execute('SELECT 1 FROM bed2 LIMIT 1').fetchone():
            text=(ROOT/'genomicsqlite'/'bedtools__closest_empty_b.sql').read_text()
        cursor=None
        for statement in statements(text):
            if cursor is not None:
                cursor.fetchall();cursor.close()
            cursor=self.db.execute(statement)
        return cursor
    def query(self,text):return self.execute(text).fetchall()


def statements(text):
    buffer=''
    for char in text:
        buffer+=char
        if char==';' and sqlite3.complete_statement(buffer):
            yield buffer;buffer=''
    if buffer.strip() and re.sub(r'--[^\n]*','',buffer).strip():yield buffer
