"""Timed GPU guards and small metadata results; compilation is excluded."""
import ctypes as C
import time
from native_execution import *
execute_materialized=bind("duckdb_execute_prepared",C.c_int,ptr,C.POINTER(Result))
column_count=bind("duckdb_column_count",idx,C.POINTER(Result))
row_count=bind("duckdb_row_count",idx,C.POINTER(Result))
value_varchar=bind("duckdb_value_varchar",ptr,C.POINTER(Result),idx,idx)

def guarded_bounds(connection,sql):
    statement=ptr(); result=Result()
    connection.clear_result()
    try:
        started=time.perf_counter()
        if prepare_query(connection.connection,sql.encode(),C.byref(statement)):
            raise RuntimeError(prepare_error(statement).decode())
        compilation=time.perf_counter()-started
        before=process_io(); started=time.perf_counter()
        if execute_materialized(statement,C.byref(result)):
            raise RuntimeError(result_error(C.byref(result)).decode())
        seconds=time.perf_counter()-started; after=process_io()
        if not value_int64(C.byref(result),0,0):
            raise ValueError('128-base interval guard failed')
        return {'seconds':seconds,'compile_seconds':compilation,'rows':1,
                'guard_passed':True,'physical_io':{k:after[k]-before[k] for k in before}}
    finally:
        destroy_result(C.byref(result)); destroy_prepare(C.byref(statement))

def small(c,sql,kinds):
 c.clear_result();statement=ptr();result=Result()
 try:
  started=time.perf_counter()
  if prepare_query(c.connection,sql.encode(),C.byref(statement)):raise RuntimeError(prepare_error(statement).decode())
  compilation=time.perf_counter()-started;before=process_io();started=time.perf_counter()
  if execute_materialized(statement,C.byref(result)):raise RuntimeError(result_error(C.byref(result)).decode())
  seconds=time.perf_counter()-started;after=process_io();data=[]
  for row in range(row_count(C.byref(result))):
   values=[]
   for col,kind in enumerate(kinds):
    if kind=='str':
     p=value_varchar(C.byref(result),col,row)
     try:values.append(C.string_at(p).decode())
     finally:free(p)
    else:values.append(value_int64(C.byref(result),col,row))
   data.append(values)
  return {'seconds':seconds,'compile_seconds':compilation,'rows':len(data),'data':data,
      'physical_io':{k:after[k]-before[k] for k in before}}
 finally:destroy_result(C.byref(result));destroy_prepare(C.byref(statement))
