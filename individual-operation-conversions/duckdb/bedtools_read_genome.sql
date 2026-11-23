CREATE OR REPLACE TABLE genome AS
SELECT *, row_number() OVER () AS _row_id
FROM read_csv('genome.txt', delim='	', quote='', escape='', header=false,
    auto_detect=false, parallel=false,
    columns={'chrom':'VARCHAR', 'size':'BIGINT'});
SELECT CASE WHEN EXISTS (SELECT 1 FROM genome WHERE size IS NULL OR size <= 0 OR chrom IS NULL)
    OR EXISTS (SELECT 1 FROM genome GROUP BY chrom HAVING count(*) > 1)
    THEN error('Genome requires unique chromosomes with positive lengths') ELSE 'ok' END;
-- Run after bed, bed1, and bed2 are loaded. Avoid silently dropping unknown contigs.
SELECT CASE WHEN EXISTS (
    SELECT 1 FROM (
        SELECT chrom,chromEnd FROM bed
        UNION ALL SELECT chrom,chromEnd FROM bed1
        UNION ALL SELECT chrom,chromEnd FROM bed2
    ) b LEFT JOIN genome g USING (chrom) WHERE g.chrom IS NULL OR b.chromEnd > g.size
) THEN error('BED chromosome missing from genome or interval exceeds chromosome length')
    ELSE 'ok' END AS validation;
-- Precompute once: in-query aggregate CTEs can prevent efficient IE_JOIN plans.
-- Padding separates neighboring chromosomes even after window -w 1000 expansion.
CREATE OR REPLACE TABLE genome_offsets AS
SELECT chrom,COALESCE(sum(size + 2001) OVER (ORDER BY _row_id
    ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING),0)::BIGINT AS base FROM genome;
