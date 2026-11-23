-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
WITH stats AS (
    SELECT RNAME,count(*) FILTER (WHERE (FLAG & 4) = 0) AS mapped,
           count(*) FILTER (WHERE (FLAG & 4) != 0) AS unmapped FROM sam GROUP BY RNAME
), results AS (
    SELECT r.RNAME,r.sequence_length,COALESCE(s.mapped,0) AS mapped_reads,
           COALESCE(s.unmapped,0) AS unmapped_reads,r.ref_order
    FROM sam_references r LEFT JOIN stats s USING (RNAME)
    UNION ALL SELECT '*',0,0,COALESCE((SELECT mapped + unmapped FROM stats WHERE RNAME = '*'),0),
                    (SELECT COALESCE(max(ref_order),0) + 1 FROM sam_references)
)
SELECT RNAME,sequence_length,mapped_reads,unmapped_reads FROM results ORDER BY ref_order;
