"""Explicit input preparation, before loading the GPU extension.

BED views only describe computations; those computations run in the operation's
SELECT. The small numbers tables contain constants, not genomic results. SAM
preparation copies records into primitive columns because Sirius rejects lists.
"""
import math
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parent


class PreparedInputs(dict):
    """Keep any temporary Parquet inputs alive until the connection closes."""
    def __init__(self):
        super().__init__()
        self.directory = None

    def materialize(self, connection, name, select):
        if self.directory is None:
            self.directory = tempfile.TemporaryDirectory(prefix='sirius-inputs-')
        path = Path(self.directory.name)/(name+'.parquet')
        literal = "'"+path.as_posix().replace("'", "''")+"'"
        # DuckDB-native GPU scans can depend on checkpointed disk storage.
        # Parquet also covers temporary/in-memory preparation without depending
        # on visibility of native temporary-table append buffers.
        connection.execute(f'COPY ({select}) TO {literal} (FORMAT PARQUET)')
        connection.execute(f'CREATE OR REPLACE TEMP VIEW {name} AS SELECT * FROM read_parquet({literal})')

    def close(self):
        if self.directory is not None:
            self.directory.cleanup()
            self.directory = None


def prepare(connection, family, operation=None):
    prepared = PreparedInputs()
    if family == 'bedtools':
        # Metadata-only empty-input guards let DuckDB prune scalar expressions
        # that this Sirius release cannot evaluate on zero-row GPU columns.
        # No genomic result is computed or cached here.
        for table in ('bed','bed1','bed2','bed_shuffled'):
            exists=connection.execute(f'SELECT EXISTS(SELECT 1 FROM {table} LIMIT 1)').fetchone()[0]
            connection.execute(f'CREATE OR REPLACE TEMP MACRO _sirius_has_{table}() AS {str(exists).upper()}')
        if operation in (None,'annotate'):
            if connection.execute('''SELECT count(*)>0 FROM bed
                WHERE chromStart//34359738368<>(chromEnd-1)//34359738368''').fetchone()[0]:
                raise ValueError('annotate: interval exceeds native binning range')
        connection.execute((ROOT/'sirius/prepare.sql').read_text(encoding='utf-8'))
        if operation in (None,'makewindows'):
            prepared.materialize(connection,'sirius_numbers','''SELECT range AS n FROM range(
                (SELECT COALESCE(max((chromEnd-chromStart-1)//1000),-1)+1 FROM bed))''')
        if operation in (None,'reldist'):
            prepared.materialize(connection,'sirius_reldist_bins','SELECT range AS bin FROM range(51)')
        if operation in (None,'closest'):
            prepared['closest_empty_b'] = connection.execute('SELECT count(*)=0 FROM bed2').fetchone()[0]
        return prepared
    if family == 'samtools':
        if operation in (None,'collate'):
            exists=connection.execute('SELECT EXISTS(SELECT 1 FROM sam LIMIT 1)').fetchone()[0]
            connection.execute(f'CREATE OR REPLACE TEMP MACRO _sirius_has_sam() AS {str(exists).upper()}')
            prepared.materialize(connection,'sirius_sam','''SELECT * REPLACE (array_to_string(tags,chr(9)) AS tags),
                hash(QNAME) AS _qname_hash FROM sam''')
        if operation in (None,'sort'):
            exists=connection.execute('SELECT EXISTS(SELECT 1 FROM sam_shuffled LIMIT 1)').fetchone()[0]
            connection.execute(f'CREATE OR REPLACE TEMP MACRO _sirius_has_sam_shuffled() AS {str(exists).upper()}')
            prepared.materialize(connection,'sirius_sam_shuffled',
                'SELECT * REPLACE (array_to_string(tags,chr(9)) AS tags) FROM sam_shuffled')
        return prepared
    raise ValueError(f'Unknown query family: {family}')


def format_rows(name, rows, context=None):
    """Restore only presentation performed by unsupported printf/string casts.

    No interval searches, grouping, sorting, or sequence transforms happen here.
    """
    context = context or {}
    if name == 'bedtools/igv':
        yield 'snapshotDirectory ./\n'
        for chrom, start, end, *_ in rows:
            yield f'goto {chrom}:{start}-{end}\n'
            yield f'snapshot {chrom}_{start}_{end}.png\n'
        return
    if name == 'bedtools/links':
        yield ('<html>\n\t<body>\n<title>processed.bed</title>\n'
               '<br>Firefox users: Press and hold the "apple" or "alt" key and click link to open in new tab.\n'
               '<p style="font-family:courier">\n<table border="0" align="justify"\n'
               '<h3>BED Entries from: stdin </h3>\n')
        for chrom, start, end, label, score, strand in rows:
            yield (f'<tr>\n\t<td>\n\t\t<a href=http://genome.ucsc.edu/cgi-bin/hgTracks?org=human&db=hg18&position='
                   f'{chrom}:{start}-{end}>{chrom}:{start+1}-{end}</a>\n\t</td>\n\t<td>\n{label}\n'
                   f'\t</td>\n\t<td>\n{score}\n\t</td>\n\t<td>\n{strand}\n\t</td>\n</tr>\n')
        yield '</table>\n</p>\n\t</body>\n</html>\n'
        return
    formats = {
        'bedtools/map': {6: '.10g'}, 'bedtools/coverage': {9: '.7f'},
        'bedtools/annotate': {6: '.6f', 7: '.6f'}, 'bedtools/jaccard': {2: '.6g'},
        'bedtools/genomecov': {4: '.6g'}, 'bedtools/reldist': {0: '.2f', 3: '.3f'},
        'bedtools/summary': {4: '.9f', 5: '.9f', 6: '.9f', 9: '.9f'},
    }
    for row in rows:
        values = list(row)
        for col, fmt in formats.get(name, {}).items():
            value = values[col]
            if value is None:
                values[col] = '.' if name == 'bedtools/map' else '-1'
            elif name == 'bedtools/summary' and values[0] == 'all' and col in (4, 5, 6):
                values[col] = '1.0'
            elif name == 'bedtools/summary' and col == 9 and math.isnan(value):
                values[col] = '-nan'
            else:
                values[col] = format(value, fmt)
        if name == 'bedtools/closest' and context.get('closest_empty_b'):
            values = values[:9]
        if name.startswith('samtools/') and name != 'samtools/idxstats':
            # tags is a tab-delimited string in the prepared primitive schema.
            if values[-1] in ('', None):
                values.pop()
        yield '\t'.join('' if value is None else str(value) for value in values)+'\n'
