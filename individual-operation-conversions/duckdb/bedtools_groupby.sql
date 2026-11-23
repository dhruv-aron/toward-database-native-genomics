CREATE OR REPLACE TEMP TABLE _bedtools_groupby_stats AS
 SELECT chrom,count(chromStart) AS n,min(_row_id) AS first_id,max(_row_id) AS last_id,count(*) AS records FROM bed GROUP BY chrom;
SET VARIABLE _bedtools_groupby_query=CASE WHEN NOT EXISTS(
 SELECT 1 FROM _bedtools_groupby_stats WHERE last_id-first_id+1<>records)
 THEN 'SELECT chrom,n AS count FROM _bedtools_groupby_stats ORDER BY first_id'
 ELSE '-- groupby groups consecutive equal keys, without implicitly sorting its input.
WITH marked AS (
    SELECT *, CASE WHEN lag(chrom) OVER (ORDER BY _row_id) = chrom THEN 0 ELSE 1 END AS new_group
    FROM bed
), grouped AS (
    SELECT *, sum(new_group) OVER (ORDER BY _row_id ROWS UNBOUNDED PRECEDING) AS grp FROM marked
)
SELECT chrom,count(chromStart) AS count FROM grouped GROUP BY grp,chrom ORDER BY grp' END;
SELECT * FROM query(getvariable('_bedtools_groupby_query'));
