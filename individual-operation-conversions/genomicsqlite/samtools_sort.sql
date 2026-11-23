-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
SELECT s.QNAME,s.FLAG,s.RNAME,s.POS,s.MAPQ,s.CIGAR,s.RNEXT,s.PNEXT,s.TLEN,s.SEQ,s.QUAL,s.tags FROM sam_shuffled s LEFT JOIN sam_shuffled_references r USING(RNAME) ORDER BY coalesce(r.ref_order,9223372036854775807),s.POS,(s.FLAG&16),s._row_id;
