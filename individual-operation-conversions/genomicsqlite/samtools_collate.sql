-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT QNAME,FLAG,RNAME,POS,MAPQ,CIGAR,RNEXT,PNEXT,TLEN,SEQ,QUAL,tags FROM sam ORDER BY QNAME COLLATE BINARY,_row_id;
