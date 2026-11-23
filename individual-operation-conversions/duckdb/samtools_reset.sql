-- Record-level samtools reset (default options), without mutating the source.
-- Secondary/supplementary records are discarded; all aux tags are retained.
SELECT QNAME, ((FLAG & ~(2 | 16 | 32)) | 4 | CASE WHEN (FLAG & 1) != 0 THEN 8 ELSE 0 END) AS FLAG,
       '*' AS RNAME,0::BIGINT AS POS,0 AS MAPQ,'*' AS CIGAR,'*' AS RNEXT,
       0::BIGINT AS PNEXT,0::BIGINT AS TLEN,
       CASE WHEN (FLAG & 16) != 0 AND SEQ != '*'
            THEN translate(reverse(upper(SEQ)),'=ACMGRSVTWYHKDBN','=TGKCYSBAWRDMHVN') ELSE SEQ END AS SEQ,
       CASE WHEN (FLAG & 16) != 0 AND QUAL != '*' THEN reverse(QUAL) ELSE QUAL END AS QUAL,
       tags
FROM sam WHERE (FLAG & (256 | 2048)) = 0 ORDER BY _row_id;
