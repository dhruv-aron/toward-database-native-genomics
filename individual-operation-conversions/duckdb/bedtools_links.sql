-- Default links -i processed.bed. Return a single-column text stream.
WITH lines AS (
    SELECT '<html>' || chr(10) || chr(9) || '<body>' || chr(10) ||
           '<title>processed.bed</title>' || chr(10) ||
           '<br>Firefox users: Press and hold the "apple" or "alt" key and click link to open in new tab.' || chr(10) ||
           '<p style="font-family:courier">' || chr(10) ||
           '<table border="0" align="justify"' || chr(10) ||
           '<h3>BED Entries from: stdin </h3>' AS line,0::BIGINT AS ord
    UNION ALL
    SELECT CASE WHEN chrom IS NULL OR chromStart IS NULL OR chromEnd IS NULL OR name IS NULL OR score IS NULL OR strand IS NULL THEN NULL ELSE concat('<tr>
	<td>
		<a href=http://genome.ucsc.edu/cgi-bin/hgTracks?org=human&db=hg18&position=',chrom,':',chromStart,'-',chromEnd,'>',chrom,':',chromStart+1,'-',chromEnd,'</a>
	</td>
	<td>
',name,'
	</td>
	<td>
',score,'
	</td>
	<td>
',strand,'
	</td>
</tr>') END,_row_id FROM bed
    UNION ALL SELECT '</table>' || chr(10) || '</p>' || chr(10) || chr(9) || '</body>' || chr(10) || '</html>',
                           COALESCE((SELECT max(_row_id)+1 FROM bed),1)
)
SELECT line FROM lines ORDER BY ord;
