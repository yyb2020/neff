"""Minimal HTTP range file object for h5py: downloads only the bytes that are needed.
Does not use fsspec."""
import io
import time
import random
import requests


class RangeFile(io.RawIOBase):
    def __init__(self, url, block=4 << 20, session=None, max_cache=64):
        self.url, self.block, self.max_cache = url, block, max_cache
        self.s = session or requests.Session()
        h = None
        for k in range(6):
            try:
                h = self.s.head(url, timeout=90, allow_redirects=True)
                h.raise_for_status()
                break
            except Exception as e:
                h = None
                if k == 5: raise
                time.sleep(1.5 * (k + 1) + random.random())
        self.size = int(h.headers['content-length'])
        self.pos = 0
        self.cache = {}

    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off)
        return self.pos

    def _blk(self, i):
        d = self.cache.get(i)
        if d is not None: return d
        a = i * self.block
        b = min(a + self.block, self.size) - 1
        last = None
        for k in range(6):
            try:
                r = self.s.get(self.url, headers={'Range': f'bytes={a}-{b}'}, timeout=120)
                r.raise_for_status()
                d = r.content
                break
            except Exception as e:
                last = e
                d = None
                time.sleep(1.5 * (k + 1) + random.random())
        if d is None: raise last
        if len(self.cache) > self.max_cache: self.cache.clear()
        self.cache[i] = d
        return d

    def readinto(self, buf):
        n = min(len(buf), self.size - self.pos)
        if n <= 0: return 0
        out = bytearray()
        p = self.pos
        while len(out) < n:
            i = p // self.block
            d = self._blk(i)
            off = p - i * self.block
            take = min(n - len(out), len(d) - off)
            if take <= 0: break
            out += d[off:off + take]
            p += take
        m = len(out)
        buf[:m] = out
        self.pos += m
        return m

    def read(self, n=-1):
        if n < 0: n = self.size - self.pos
        b = bytearray(n)
        m = self.readinto(b)
        return bytes(b[:m])
