"""Prewarm inputs and hold read-only, shared file mappings with mlock."""
from contextlib import contextmanager
import ctypes as C
import os
from pathlib import Path
import resource

LIBC=C.CDLL(None,use_errno=True)
LIBC.mmap.argtypes=[C.c_void_p,C.c_size_t,C.c_int,C.c_int,C.c_int,C.c_longlong]
LIBC.mmap.restype=C.c_void_p
for name in ('mlock','munlock','munmap'):
    getattr(LIBC,name).argtypes=[C.c_void_p,C.c_size_t]
LIBC.mincore.argtypes=[C.c_void_p,C.c_size_t,C.c_void_p]


def warm(paths):
    for path in paths:
        with Path(path).open('rb') as source:
            while source.read(16*1024*1024):
                pass


@contextmanager
def resident(paths,lock=True):
    paths=list(dict.fromkeys(Path(p).resolve() for p in paths))
    warm(paths)
    mappings=[]
    page=os.sysconf('SC_PAGE_SIZE')
    if lock:
        needed=sum((p.stat().st_size+page-1)//page*page for p in paths)
        soft,hard=resource.getrlimit(resource.RLIMIT_MEMLOCK)
        if soft!=resource.RLIM_INFINITY and needed>soft:
            if hard!=resource.RLIM_INFINITY and needed>hard:
                raise RuntimeError(f'mlock needs {needed} bytes; raise the memlock limit first')
            resource.setrlimit(resource.RLIMIT_MEMLOCK,(needed,hard))
    try:
        if lock:
            for path in paths:
                size=path.stat().st_size
                if not size: continue
                fd=os.open(path,os.O_RDONLY)
                try: address=LIBC.mmap(None,size,1,1,fd,0)  # PROT_READ, MAP_SHARED
                finally: os.close(fd)
                if address==C.c_void_p(-1).value:
                    raise OSError(C.get_errno(),f'mmap failed: {path}')
                mappings.append((address,size))
                if LIBC.mlock(address,size):
                    raise OSError(C.get_errno(),f'mlock failed: {path}')
                pages=(size+page-1)//page
                status=(C.c_ubyte*pages)()
                if LIBC.mincore(address,size,status) or not all(x&1 for x in status):
                    raise RuntimeError(f'Not all locked file pages are resident: {path}')
        yield
    finally:
        for address,size in reversed(mappings):
            LIBC.munlock(address,size)
            LIBC.munmap(address,size)
