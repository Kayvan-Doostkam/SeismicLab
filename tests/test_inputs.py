import unittest
import sl_motion as m


class MotionTests(unittest.TestCase):
    def test_reproducible(self):
        row = dict(mode='synth', duration=5, rise=1, fall=2, freq=2, seed=42, pga=.3)
        a = m.make_motion(row).a
        self.assertAlmostEqual(max(abs(a)), .3)
        m.np.testing.assert_array_equal(a, m.make_motion(row).a)

    def test_invalid_csv(self):
        with self.assertRaises(m.FieldError):
            m.make_motion(dict(mode='file', text='time_s,ag_g\n0,0'))

    def test_local_records(self):
        expected = dict(el=.31882, kobe=.83414418, sendai=.41795822, loma=.555024)
        for key, peak in expected.items():
            with self.subTest(record=key):
                if not (m.ROOT/'records'/m.RECORDS[key][0]).exists():
                    self.skipTest('Run download_records.py first')
                self.assertAlmostEqual(max(abs(m.builtin(key)[2])), peak)
