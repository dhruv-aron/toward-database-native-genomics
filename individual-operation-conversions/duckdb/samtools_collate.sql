-- Dropping QNAME from the sort key is safe only when the full name-to-hash
-- mapping is injective. Both distinct counts are exact, including NULL names.
SET VARIABLE _cpu_collate_collision_free=(SELECT current_setting('default_collation')=''
 AND count(DISTINCT hash(QNAME))=count(DISTINCT QNAME)+CASE WHEN count(*)>count(QNAME) THEN 1 ELSE 0 END FROM sam);
SET VARIABLE _cpu_collate_query=CASE WHEN getvariable('_cpu_collate_collision_free') THEN
 'SELECT * EXCLUDE(_row_id) FROM sam ORDER BY hash(QNAME),_row_id' ELSE '-- All records with the same name must be contiguous. Group order is unspecified.
-- QNAME breaks hash collisions; hash alone cannot guarantee collation.
SELECT * EXCLUDE (_row_id) FROM sam ORDER BY hash(QNAME),QNAME,_row_id' END;
SELECT * FROM query(getvariable('_cpu_collate_query'));
