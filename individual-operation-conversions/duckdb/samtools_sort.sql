
SET VARIABLE _cpu_fast=(SELECT count(*)=0 FROM sam_shuffled s LEFT JOIN sam_shuffled_references r USING(RNAME)
 WHERE s.POS IS NULL OR s.FLAG IS NULL OR s._row_id IS NULL OR r.ref_order IS NULL OR r.ref_order<0 OR r.ref_order>=256 OR s.POS<0 OR s.POS>=268435456 OR s._row_id<0 OR s._row_id>=33554432);
SET VARIABLE _cpu_query=CASE WHEN getvariable('_cpu_fast') THEN '-- Coordinate sort uses @SQ reference order, then position and reverse flag.
SELECT s.* EXCLUDE (_row_id)
FROM sam_shuffled s LEFT JOIN sam_shuffled_references r USING (RNAME)
ORDER BY ((r.ref_order*268435456+s.POS)*2+(s.FLAG & 16)//16)*33554432+s._row_id' ELSE '-- Coordinate sort uses @SQ reference order, then position and reverse flag.
SELECT s.* EXCLUDE (_row_id)
FROM sam_shuffled s LEFT JOIN sam_shuffled_references r USING (RNAME)
ORDER BY COALESCE(r.ref_order,9223372036854775807),s.POS,(s.FLAG & 16),s._row_id' END;
SELECT * FROM query(getvariable('_cpu_query'));
