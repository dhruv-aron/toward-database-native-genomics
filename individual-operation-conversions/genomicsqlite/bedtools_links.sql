-- GenomicSQLite 0.9.4 / SQLite SQL; use the bundled runtime.py helpers.
-- Default links -i processed.bed. Return a single-column text stream.
WITH lines AS (
    SELECT '<html>' || char(10) || char(9) || '<body>' || char(10) ||
           '<title>processed.bed</title>' || char(10) ||
           '<br>Firefox users: Press and hold the "apple" or "alt" key and click link to open in new tab.' || char(10) ||
           '<p style="font-family:courier">' || char(10) ||
           '<table border="0" align="justify"' || char(10) ||
           '<h3>BED Entries from: stdin </h3>' AS line,0 AS ord
    UNION ALL
    SELECT '<tr>' || char(10) || char(9) || '<td>' || char(10) || char(9) || char(9) ||
           '<a href=http://genome.ucsc.edu/cgi-bin/hgTracks?org=human&db=hg18&position=' ||
           chrom || ':' || chromStart || '-' || chromEnd || '>' ||
           chrom || ':' || (chromStart+1) || '-' || chromEnd || '</a>' || char(10) ||
           char(9) || '</td>' || char(10) || char(9) || '<td>' || char(10) || name || char(10) ||
           char(9) || '</td>' || char(10) || char(9) || '<td>' || char(10) || score || char(10) ||
           char(9) || '</td>' || char(10) || char(9) || '<td>' || char(10) || strand || char(10) ||
           char(9) || '</td>' || char(10) || '</tr>',_row_id FROM bed
    UNION ALL SELECT '</table>' || char(10) || '</p>' || char(10) || char(9) || '</body>' || char(10) || '</html>',
                           COALESCE((SELECT max(_row_id)+1 FROM bed),1)
)
SELECT line FROM lines ORDER BY ord;
