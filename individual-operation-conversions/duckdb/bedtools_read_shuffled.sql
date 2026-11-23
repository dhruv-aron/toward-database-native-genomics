-- Stable input order preserves duplicates and CLI output order.
CREATE OR REPLACE TABLE bed_shuffled AS
SELECT *, row_number() OVER () AS _row_id
FROM read_csv('shuffled.bed', delim='\t', quote='', escape='', header=false,
    auto_detect=false, parallel=false, nullstr='',
    columns={'chrom':'VARCHAR', 'chromStart':'BIGINT', 'chromEnd':'BIGINT',
             'name':'VARCHAR', 'score':'BIGINT', 'strand':'VARCHAR'});
-- BED6 from bamtobed, with positive-length intervals, is the supported contract.
SELECT CASE WHEN EXISTS (SELECT 1 FROM bed_shuffled
    WHERE chromStart IS NULL OR chromEnd IS NULL OR chromStart < 0 OR chromEnd <= chromStart OR chrom IS NULL
       OR name IS NULL OR score IS NULL OR strand IS NULL)
    THEN error('Expected BED6 with nonnegative start, positive length, and numeric score')
    ELSE 'ok' END AS validation;
