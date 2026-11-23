"""DuckDB C API execution with a native chunk sink, without Python row export."""
import ctypes as C
import sys
import time
from pathlib import Path

import _duckdb


class Result(C.Structure):
    _fields_ = [('column_count', C.c_uint64), ('row_count', C.c_uint64),
                ('rows_changed', C.c_uint64), ('columns', C.c_void_p),
                ('error', C.c_void_p), ('internal', C.c_void_p)]


lib = C.CDLL(_duckdb.__file__)


def bind(name, restype, *args):
    function = getattr(lib, name)
    function.restype = restype
    function.argtypes = list(args)
    return function


ptr = C.c_void_p
idx = C.c_uint64
rp = C.POINTER(Result)
create_config = bind('duckdb_create_config', C.c_int, C.POINTER(ptr))
set_config = bind('duckdb_set_config', C.c_int, ptr, C.c_char_p, C.c_char_p)
destroy_config = bind('duckdb_destroy_config', None, C.POINTER(ptr))
open_ext = bind('duckdb_open_ext', C.c_int, C.c_char_p, C.POINTER(ptr), ptr, C.POINTER(ptr))
connect = bind('duckdb_connect', C.c_int, ptr, C.POINTER(ptr))
disconnect = bind('duckdb_disconnect', None, C.POINTER(ptr))
close_db = bind('duckdb_close', None, C.POINTER(ptr))
free = bind('duckdb_free', None, ptr)
query = bind('duckdb_query', C.c_int, ptr, C.c_char_p, rp)
destroy_result = bind('duckdb_destroy_result', None, rp)
result_error = bind('duckdb_result_error', C.c_char_p, rp)
value_int64 = bind('duckdb_value_int64', C.c_int64, rp, idx, idx)
prepare_query = bind('duckdb_prepare', C.c_int, ptr, C.c_char_p, C.POINTER(ptr))
prepare_error = bind('duckdb_prepare_error', C.c_char_p, ptr)
destroy_prepare = bind('duckdb_destroy_prepare', None, C.POINTER(ptr))
execute_stream = bind('duckdb_execute_prepared_streaming', C.c_int, ptr, rp)
fetch_chunk = bind('duckdb_fetch_chunk', ptr, Result)
chunk_size = bind('duckdb_data_chunk_get_size', idx, ptr)
destroy_chunk = bind('duckdb_destroy_data_chunk', None, C.POINTER(ptr))
chunk_vector = bind('duckdb_data_chunk_get_vector', ptr, ptr, idx)
vector_data = bind('duckdb_vector_get_data', ptr, ptr)
vector_validity = bind('duckdb_vector_get_validity', ptr, ptr)
valid_row = bind('duckdb_validity_row_is_valid', C.c_bool, ptr, idx)
vector_type = bind('duckdb_vector_get_column_type', ptr, ptr)
type_id = bind('duckdb_get_type_id', C.c_int, ptr)
destroy_type = bind('duckdb_destroy_logical_type', None, C.POINTER(ptr))


def process_io():
    fields = {}
    for line in Path('/proc/self/io').read_text().splitlines():
        key, value = line.split(':')
        fields[key] = int(value)
    return {key: fields[key] for key in ('read_bytes', 'write_bytes')}


def sample_row(chunk, row, kinds):
    values = []
    for column, kind in enumerate(kinds):
        vector = chunk_vector(chunk, column)
        validity = vector_validity(vector)
        if validity and not valid_row(validity, row):
            raise ValueError('Unexpected null key in SAM boundary pass')
        data = vector_data(vector)
        if kind == 'VARCHAR':
            # duckdb_string_t: uint32 length + inline[12], or prefix[4]/pointer.
            address = data + 16 * row
            length = C.c_uint32.from_address(address).value
            value_ptr = address + 4 if length <= 12 else C.c_void_p.from_address(address + 8).value
            value = C.string_at(value_ptr, length).decode('utf-8')
        else:
            logical_type = ptr(vector_type(vector))
            try:
                scalars = {1: C.c_bool, 2: C.c_int8, 3: C.c_int16, 4: C.c_int32,
                           5: C.c_int64, 6: C.c_uint8, 7: C.c_uint16,
                           8: C.c_uint32, 9: C.c_uint64}
                scalar = scalars[type_id(logical_type)]
            finally:
                destroy_type(C.byref(logical_type))
            value = C.cast(data, C.POINTER(scalar))[row]
        values.append(value)
    return tuple(values)


class Connection:
    def __init__(self, database, unsigned=False, threads=8, memory='40GB'):
        self.database = ptr()
        self.connection = ptr()
        self.result = None
        config = ptr()
        create_config(C.byref(config))
        try:
            options = {'access_mode': 'READ_ONLY', 'allow_unsigned_extensions': str(unsigned).lower(),
                       'threads': str(threads), 'memory_limit': memory}
            for key, value in options.items():
                if set_config(config, key.encode(), value.encode()):
                    raise RuntimeError('Invalid configuration: ' + key)
            error = ptr()
            if open_ext(str(database).encode(), C.byref(self.database), config, C.byref(error)):
                message = C.string_at(error).decode() if error else 'Could not open database'
                if error:
                    free(error)
                raise RuntimeError(message)
            if connect(self.database, C.byref(self.connection)):
                raise RuntimeError('Could not connect')
        finally:
            destroy_config(C.byref(config))

    def clear_result(self):
        if self.result is not None:
            destroy_result(C.byref(self.result))
            self.result = None

    def execute(self, sql):
        self.clear_result()
        self.result = Result()
        if query(self.connection, sql.encode(), C.byref(self.result)):
            raise RuntimeError((result_error(C.byref(self.result)) or b'Query failed').decode())
        return self

    def fetchone(self):
        # Preparation only reads scalar integer/boolean metadata.
        return (value_int64(C.byref(self.result), 0, 0),)

    def run(self, sql, sample_every=None, kinds=None):
        """Compile first, then execute and discard *every* native data chunk.

        No COUNT wrapper, column pruning, row limit, value conversion, or writes.
        Only the SAM keys pass extracts its two range-boundary tuples.
        """
        self.clear_result()
        statement = ptr()
        prepared_started = time.perf_counter()
        try:
            if prepare_query(self.connection, sql.encode(), C.byref(statement)):
                raise RuntimeError((prepare_error(statement) or b'Prepare failed').decode())
            compile_seconds = time.perf_counter() - prepared_started
            result = Result()
            rows = chunks = 0
            samples = []
            before_io = process_io()
            started = time.perf_counter()
            try:
                if execute_stream(statement, C.byref(result)):
                    raise RuntimeError((result_error(C.byref(result)) or b'Execution failed').decode())
                while True:
                    chunk = ptr(fetch_chunk(result))
                    if not chunk:
                        break
                    try:
                        size = chunk_size(chunk)
                        if sample_every:
                            boundary = max(sample_every, ((rows + sample_every - 1) // sample_every) * sample_every)
                            while boundary < rows + size:
                                samples.append(sample_row(chunk, boundary - rows, kinds))
                                boundary += sample_every
                        rows += size
                        chunks += 1
                    finally:
                        destroy_chunk(C.byref(chunk))
                error = result_error(C.byref(result))
                if error:
                    raise RuntimeError(error.decode())
                seconds = time.perf_counter() - started
                after_io = process_io()
            finally:
                destroy_result(C.byref(result))
            return {'seconds': seconds, 'compile_seconds': compile_seconds, 'rows': rows,
                    'chunks': chunks, 'boundaries': samples,
                    'physical_io': {key: after_io[key] - before_io[key] for key in before_io}}
        finally:
            destroy_prepare(C.byref(statement))

    def close(self):
        self.clear_result()
        disconnect(C.byref(self.connection))
        close_db(C.byref(self.database))
