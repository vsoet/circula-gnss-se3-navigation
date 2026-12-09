import io
import math
from pathlib import Path
import tempfile
import unittest

from cgnss.rinex2_nav import convert

try:
    import numpy
except ImportError:
    numpy=None


class RinexInputTests(unittest.TestCase):
    def test_converted_record_keeps_transmission_time(self):
        s=f"{'2.11':>9}           N: GPS NAV DATA\n"+" "*60+"END OF HEADER\n"
        s+="01 21 12 09 12 00  0.0"+f"{0:19.12E}"*3+"\n"
        for i in range(7):
            s+="   "+"".join(f"{v:19.12E}" for v in (500400 if i==6 else 0,0,0,0))+"\n"
        v=list(convert(io.StringIO(s)))
        self.assertEqual(v[2][:23],"G01 2021 12 09 12 00 00")
        self.assertEqual(float(v[-1][4:23]),500400)

    @unittest.skipIf(numpy is None,"NumPy not installed")
    def test_only_glonass_changes_are_accepted_in_gps_replay(self):
        from cgnss.tokyo_fusion import readobs
        hdr=lambda c,l:f"{c:<60}{l}\n"
        s=hdr("G    2 C1C L1C","SYS / # / OBS TYPES")
        s+=hdr(" 2021 12 09 13 00 00.0 GPS","TIME OF FIRST OBS")
        s+=hdr("","END OF HEADER")
        s+=">                              4  1\n"
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"x.obs"
            f.write_text(s+hdr("","GLONASS SLOT / FRQ #"))
            self.assertEqual(readobs(f),{})
            f.write_text(s+hdr("","SYS / # / OBS TYPES"))
            with self.assertRaises(ValueError):
                readobs(f)
