SELECT * EXCLUDE (_row_id,_qname_hash) FROM sirius_sam WHERE _qname_hash>=4611686018427387904::UBIGINT AND _qname_hash<9223372036854775808::UBIGINT ORDER BY _qname_hash,QNAME,_row_id;
