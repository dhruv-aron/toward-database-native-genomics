-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
-- @closest-empty-b: runtime binds the native nine-column empty-B result.
WITH ends AS(
 SELECT a.*, (SELECT max(chromEnd) FROM bed2 WHERE chrom=a.chrom AND chromEnd<=a.chromStart) AS left_end,
 (SELECT min(chromStart) FROM bed2 WHERE chrom=a.chrom AND chromStart>=a.chromEnd) AS right_start FROM bed1 a
 WHERE NOT EXISTS(SELECT 1 FROM bed2 b WHERE b.rowid IN genomic_range_rowids('bed2',a.chrom,a.chromStart,a.chromEnd) AND CAST(b.chrom AS BLOB)=CAST(a.chrom AS BLOB) AND b.chromStart<a.chromEnd AND b.chromEnd>a.chromStart)
),nearest AS(
 SELECT *,min(coalesce(chromStart-left_end+1,9223372036854775807),coalesce(right_start-chromEnd+1,9223372036854775807)) AS distance FROM ends
), candidates AS(
 SELECT a._row_id AS aid,b._row_id AS bid FROM bed1 a JOIN bed2 b ON b.rowid IN genomic_range_rowids('bed2',a.chrom,a.chromStart,a.chromEnd) AND CAST(b.chrom AS BLOB)=CAST(a.chrom AS BLOB) AND b.chromStart<a.chromEnd AND b.chromEnd>a.chromStart
 UNION ALL SELECT a._row_id,b._row_id FROM nearest a JOIN bed2 b ON b.chrom=a.chrom AND b.chromEnd=a.left_end AND a.chromStart-b.chromEnd+1=a.distance
 UNION ALL SELECT a._row_id,b._row_id FROM nearest a JOIN bed2 b ON b.chrom=a.chrom AND b.chromStart=a.right_start AND b.chromStart-a.chromEnd+1=a.distance
),hits AS(SELECT aid,bid FROM candidates)
SELECT a.chrom,a.chromStart,a.chromEnd,a.name,a.score,a.strand,coalesce(b.chrom,'.') AS b_chrom,coalesce(b.chromStart,-1) AS b_start,coalesce(b.chromEnd,-1) AS b_end,
 coalesce(b.name,'.') AS b_name,coalesce(b.score,-1) AS b_score,coalesce(b.strand,'.') AS b_strand
FROM bed1 a LEFT JOIN hits h ON h.aid=a._row_id LEFT JOIN bed2 b ON b._row_id=h.bid ORDER BY a._row_id,b._row_id;
