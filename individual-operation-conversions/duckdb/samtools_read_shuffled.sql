-- Read once, retain headers, and preserve alignment order. Tags remain VARCHAR[].
CREATE OR REPLACE TEMP TABLE sam_shuffled_raw AS
SELECT column0 AS line,row_number() OVER () AS _row_id
FROM read_csv('shuffled.sam', delim='\0', quote='', escape='', header=false,
    parallel=false, columns={'column0':'VARCHAR'});
CREATE OR REPLACE TABLE sam_shuffled_header AS
SELECT * FROM sam_shuffled_raw WHERE starts_with(line,'@');
CREATE OR REPLACE TABLE sam_shuffled_references AS
SELECT regexp_extract(line,'(?:^|\t)SN:([^\t]+)',1) AS RNAME,
       regexp_extract(line,'(?:^|\t)LN:([0-9]+)',1)::BIGINT AS sequence_length,
       row_number() OVER (ORDER BY _row_id) AS ref_order
FROM sam_shuffled_header WHERE starts_with(line,'@SQ' || chr(9));
CREATE OR REPLACE TABLE sam_shuffled AS
WITH parsed AS (
    SELECT string_split(line,chr(9)) AS c,_row_id FROM sam_shuffled_raw WHERE NOT starts_with(line,'@')
)
SELECT c[1] AS QNAME,c[2]::INTEGER AS FLAG,c[3] AS RNAME,c[4]::BIGINT AS POS,
       c[5]::INTEGER AS MAPQ,c[6] AS CIGAR,c[7] AS RNEXT,c[8]::BIGINT AS PNEXT,
       c[9]::BIGINT AS TLEN,c[10] AS SEQ,c[11] AS QUAL,c[12:] AS tags,_row_id
FROM parsed;
DROP TABLE sam_shuffled_raw;
