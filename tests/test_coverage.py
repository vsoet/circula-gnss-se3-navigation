import unittest
from io import BytesIO
from cgnss.coverage import gps_fields_to_utc_ns, ns_decimal, overlap, read_rover, summary


class CoverageTest(unittest.TestCase):
    def test_source_epoch(self):
        self.assertEqual(gps_fields_to_utc_ns("2021 5 17 2 33 13.005".split(),18),
                         1621218775005000000)
        with self.assertRaises(ValueError):
            ns_decimal("1.0000000001")

    def test_no_future_arrival(self):
        self.assertEqual(overlap([99,150,201],[100,200],[100,160,200]),
                         {"inside_both_time_ranges":1,
                          "median_preceding_imu_arrival_age_ms":.00005,
                          "max_preceding_imu_arrival_age_ms":.00005})

    def test_rinex_flags_and_codes(self):
        f = lambda a,b: a.ljust(60)+b+"\n"
        payload = (f("     3.03           OBSERVATION DATA", "RINEX VERSION / TYPE")
                   +f("G    2 C1C L1C", "SYS / # / OBS TYPES")
                   +f(" 2021 5 17 2 33 13.005 GPS", "TIME OF FIRST OBS")
                   +f("", "END OF HEADER")
                   +"> 2021 5 17 2 33 13.005 0 0\n> 2021 5 17 2 33 14.0 1 0\n")
        ts,codes,flags=read_rover(BytesIO(payload.encode("ascii")),18)
        self.assertEqual(len(ts),1)
        self.assertEqual(codes,{"G":["C1C","L1C"]})
        self.assertEqual(flags,{0:1,1:1})

    def test_irregular_times(self):
        self.assertEqual(summary([0,1000000,1000000,4000000])["nonpositive_steps"],1)
        self.assertEqual(summary([0,1000000,1000000,4000000])["median_step_ms"],2.)
