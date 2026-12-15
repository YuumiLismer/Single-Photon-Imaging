"""TBS2072 CH1 helper: fresh mean voltage in mV."""
import socket, time
import numpy as np


class Scope:
    def __init__(self, vdiv=0.002, navg=4):
        self.s = socket.create_connection(("192.168.0.66", 4000), 5); self.s.settimeout(5)
        self.w(f"CH1:SCALE {vdiv}"); self.w("CH1:POSITION -3"); self.w("HORIZONTAL:SCALE 0.001"); self.w("TRIGGER:A:MODE AUTO")
        self.w("ACQUIRE:MODE AVERAGE" if navg > 1 else "ACQUIRE:MODE SAMPLE")
        if navg > 1:
            self.w(f"ACQUIRE:NUMAVG {navg}")
        self.w("ACQUIRE:STATE RUN"); self.w("DATA:SOURCE CH1"); self.w("DATA:ENCDG ASCII"); self.w("DATA:WIDTH 1")
        self.w("CH1:OFFSET 0")
        time.sleep(1)
        self._scale()

    def _scale(self):
        self.m, self.o = float(self.q("WFMOUTPRE:YMULT?")), float(self.q("WFMOUTPRE:YOFF?"))
        self.z = float(self.q("WFMOUTPRE:YZERO?"))
        self.last = int(self.q("ACQUIRE:NUMACQ?"))

    def setup(self, vdiv, offset_v=0.0, tb=0.001, navg=4, bw20=True):
        """centre offset_v on screen (position 0) at vdiv; record tb s/div; navg-averaged; 20 MHz limit"""
        self.w(f"CH1:SCALE {vdiv}"); self.w("CH1:POSITION 0"); self.w(f"CH1:OFFSET {offset_v}")
        self.w(f"CH1:BANDWIDTH {'TWENTY' if bw20 else 'FULL'}"); self.w(f"HORIZONTAL:SCALE {tb}")
        self.w("ACQUIRE:MODE AVERAGE" if navg > 1 else "ACQUIRE:MODE SAMPLE")
        if navg > 1:
            self.w(f"ACQUIRE:NUMAVG {navg}")
        time.sleep(max(1.0, 3 * navg * tb * 10))        # let the running average refill
        self._scale()
        return dict(vdiv=vdiv, offset_mv=float(self.q("CH1:OFFSET?")) * 1e3, tb=tb, navg=navg,
                    bw=float(self.q("CH1:BANDWIDTH?")))

    def w(self, c):
        self.s.sendall((c + "\n").encode())

    def q(self, c):
        self.w(c); b = b""
        while not b.endswith(b"\n"):
            b += self.s.recv(65536)
        return b.decode().strip()

    def mv(self, timeout=2.0):
        """mean of the next acquisition after this call (waits for NUMACQ to advance); nan if clipped"""
        t0 = time.time()
        while int(self.q("ACQUIRE:NUMACQ?")) <= self.last and time.time() - t0 < timeout:
            time.sleep(0.01)
        y = np.array(self.q("CURVE?").split(","), float)
        self.last = int(self.q("ACQUIRE:NUMACQ?"))
        return np.nan if (np.abs(y) >= 120).any() else float(((y - self.o).mean() * self.m + self.z) * 1e3)
