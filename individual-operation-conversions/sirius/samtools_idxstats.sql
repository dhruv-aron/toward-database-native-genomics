-- Sirius stable 8d17afec / DuckDB 1.5.6. Run prepare_rewrites.prepare() before loading Sirius.
WITH stats AS (
        SELECT RNAME,sum(CASE WHEN (FLAG//4)%2=0 THEN 1 ELSE 0 END)::BIGINT AS mapped,
            sum(CASE WHEN (FLAG//4)%2<>0 THEN 1 ELSE 0 END)::BIGINT AS unmapped
        FROM sam GROUP BY RNAME), tail AS (
        SELECT '*' AS RNAME,0::BIGINT AS sequence_length,
            0::BIGINT AS mapped_reads,COALESCE(sum(mapped+unmapped),0)::BIGINT AS unmapped_reads FROM stats WHERE RNAME='*')
        SELECT RNAME,sequence_length,mapped_reads,unmapped_reads FROM (
            SELECT r.RNAME,r.sequence_length,(CASE WHEN s.mapped IS NULL THEN 0 ELSE s.mapped END) AS mapped_reads,
                (CASE WHEN s.unmapped IS NULL THEN 0 ELSE s.unmapped END) AS unmapped_reads,r.ref_order,0 AS section
            FROM sam_references r LEFT JOIN stats s USING (RNAME)
            UNION ALL SELECT *,0::BIGINT,1 FROM tail) t ORDER BY section,ref_order;
