"""Statement splitting and original complete-output SQL wrappers."""
import re

def split_sql(text):
    """Split statements, preserving semicolons in strings and SQL comments."""
    parts=[];start=0;i=0;quote=None;comment=None
    while i<len(text):
        ch=text[i];pair=text[i:i+2]
        if comment=='line':
            if ch=='\n':comment=None
        elif comment=='block':
            if pair=='*/':comment=None;i+=1
        elif quote:
            if ch==quote:
                if i+1<len(text) and text[i+1]==quote:i+=1
                else:quote=None
        elif pair=='--':comment='line';i+=1
        elif pair=='/*':comment='block';i+=1
        elif ch in "'\"":quote=ch
        elif ch==';':
            if text[start:i].strip():parts.append(text[start:i].strip())
            start=i+1
        i+=1
    tail=text[start:].strip()
    if tail and re.sub(r'--[^\n]*','',tail).strip():parts.append(tail)
    return parts

def fixmate_tables(text):
    for old,new in [('sam_raw','sam_fixmate_raw'),('sam_header','sam_fixmate_header'),
                    ('sam_references','sam_fixmate_references'),('sam','sam_fixmate')]:
        # A dot excludes filename extensions such as fixmate.sam.
        text=re.sub(r'(?<![.\w])'+old+r'(?![.\w])',new,text)
    return text

def operation_sql(family,name,text,destination='/dev/stdout'):
    if family=='samtools' and name=='fixmate':text=fixmate_tables(text)
    parts=split_sql(text)
    final=parts.pop()
    if family=='samtools' and name!='idxstats':
        final="""SELECT array_to_string(list_concat(
            [QNAME,FLAG::VARCHAR,RNAME,POS::VARCHAR,MAPQ::VARCHAR,CIGAR,RNEXT,
             PNEXT::VARCHAR,TLEN::VARCHAR,SEQ,QUAL],tags),chr(9)) AS line
            FROM ("""+final+"\n) records"
    quoted="'"+str(destination).replace("'","''")+"'"
    parts.append("COPY ("+final+"\n) TO "+quoted+
                 " (FORMAT CSV, DELIMITER '\t', QUOTE '', ESCAPE '', HEADER false)")
    return ';\n'.join(parts)+';\n'
