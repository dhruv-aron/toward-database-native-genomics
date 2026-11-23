SET VARIABLE _cpu_windows_short=(SELECT count(*)=0 FROM bed WHERE chromStart IS NULL OR chromEnd IS NULL OR chromEnd-chromStart<=0 OR chromEnd-chromStart>1000);
SET VARIABLE _cpu_windows_query=CASE WHEN getvariable('_cpu_windows_short') THEN 'SELECT chrom,chromStart,chromEnd FROM bed ORDER BY _row_id' ELSE 'SELECT chrom,w.start AS chromStart,least(w.start + 1000,chromEnd) AS chromEnd
FROM bed, unnest(range(chromStart,chromEnd,1000)) AS w(start)
ORDER BY _row_id,w.start' END;
SELECT * FROM query(getvariable('_cpu_windows_query'));
