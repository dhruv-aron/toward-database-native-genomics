-- Default CLI output as one text row per line; stdout, with no output file side effect.
WITH lines AS (
    SELECT 'snapshotDirectory ./' AS line,0::BIGINT AS ord,0 AS part
    UNION ALL SELECT 'goto ' || chrom || ':' || chromStart || '-' || chromEnd,_row_id,1 FROM bed
    UNION ALL SELECT 'snapshot ' || chrom || '_' || chromStart || '_' || chromEnd || '.png',_row_id,2 FROM bed
)
SELECT line FROM lines ORDER BY ord,part;
