# Copyright (c) 2026 Kayvan Doostkam | SPDX-License-Identifier: MIT
"""Input motions and UI validation. Stored ordinates are in g, time in seconds."""
from dataclasses import dataclass
import hashlib
import io
import math
from pathlib import Path
import re

import numpy as np
from scipy.signal import butter, sosfiltfilt

ROOT = Path(__file__).resolve().parent
G = 9.80665
# File, title, dt, count, hash (normalized line endings)
RECORDS = {
    'loma': ('RSN767_LOMAP_G03000.txt', 'Loma Prieta 1989 / Gilroy 3 000', .005, 7989,
             '128dceb6eea71a1c65f66314540e5a881cf0a3552de1bb4ee0ad762618b9088e'),
    'el': ('elCentro.AT2', 'El Centro 1940  /  NS', .02, 1559,
           'e096f0458ae7565ac8e9fac80eda018e4715a357ea4c14504ce1cfa6556c53a6'),
    'kobe': ('kobe_NS_gal.txt', 'Kobe 1995  /  JMA 193 NS', .02, 17996,
             '896eb77a95717221b6dc65aa8029cfb17c754231d4178a453a49f75b39ac5545'),
    'sendai': ('sendai_NS_gal.txt', 'Tohoku 2011  /  JMA E06 NS', .01, 36000,
               'd172dcd51145c8ef6a5c05ce90027b97840304c3636c2687b672981ec1d34dc1')
}


class FieldError(ValueError):
    def __init__(self, field, message, english=None):
        self.english = english or {
            'file':'Check CSV or AT2 in g: uniform dt 0.001–0.05 s, 10–150000 rows, duration ≤400 s, 0 < PGA ≤5 g.',
            'record':'Missing or modified record. Run download_records.py.',
            'epi':'Check horizontal distance and depth: hypocentral distance must be ≥5 and <300 km.',
            'fall':'Check fall time. Rise + fall must not exceed duration.',
            'mw':'Check magnitude and estimated PGA (0.0001–2 g).'
        }.get(field, f'{field}: enter a valid number.')
        self.field = field
        super().__init__(message)


def number(row, key, label, lo, hi, integer=False):
    try:
        v = float(str(row.get(key, '')).strip().replace('٫', '.').replace(',', '.'))
    except ValueError:
        raise FieldError(key, f'{label}: عدد وارد کنید.') from None
    if not lo <= v <= hi or (integer and not v.is_integer()):
        desc = 'عدد صحیح' if integer else 'عدد'
        raise FieldError(key, f'{label}: {desc} از {lo:g} تا {hi:g} وارد کنید.',f'{key}: enter a {"whole " if integer else ""}number from {lo:g} to {hi:g}.')
    return int(v) if integer else v


def read_at2(text):
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    if len(lines) < 5 or not re.search(r'\bG\b', lines[2], re.I):
        raise ValueError('Expected acceleration units of g')
    h = re.search(r'NPTS\s*=\s*(\d+)\s*,?\s*DT\s*=\s*([.\dEe+-]+)', lines[3], re.I)
    if h is None:
        raise ValueError('NPTS/DT missing')
    a = np.array(' '.join(lines[4:]).split(), dtype=float)
    if len(a) != int(h[1]):
        raise ValueError('NPTS mismatch')
    return float(h[2]), a


def imported(text):
    try:
        text = text.lstrip('\ufeff').strip()
        if re.search(r'NPTS\s*=', text[:1024], re.I):
            return read_at2(text)
        lines = text.splitlines()
        skip = int(lines[0].lower().replace(' ', '') in ['time_s,ag_g', 't_s,ag_g'])
        table = np.loadtxt(io.StringIO(text), delimiter=',', skiprows=skip, ndmin=2)
        if table.shape[1] != 2 or len(table) < 3:
            raise ValueError()
        t, a = table.T
        dt = (t[-1]-t[0])/(len(t)-1)
        if not np.isfinite(t).all() or not np.allclose(np.diff(t), dt, atol=1e-8, rtol=1e-5):
            raise FieldError('file', 'ستون زمان باید گام ثابت و مثبت داشته باشد.')
        return float(dt), a
    except FieldError:
        raise
    except (IndexError, TypeError, ValueError):
        raise FieldError('file', 'فایل معتبر انتخاب کنید: CSV با دو ستون time_s,ag_g یا AT2 چهارخطی با واحد g و NPTS و DT.') from None


def builtin(key):
    if key not in RECORDS:
        raise FieldError('record', 'رکورد را انتخاب کنید.')
    name, title, dt, count, digest = RECORDS[key]
    if not (ROOT/'records'/name).exists():
        raise FieldError('record','Run download_records.py / ابتدا download_records.py را اجرا کنید.')
    raw = (ROOT/'records'/name).read_bytes().replace(b'\r\n', b'\n')
    if hashlib.sha256(raw).hexdigest() != digest:
        raise FieldError('record', f'فایل {name} تغییر کرده است. آن را از نسخه اصلی بازیابی کنید.')
    if key == 'el':
        dt, a = read_at2(raw.decode('ascii'))
    elif key == 'loma':
        a = np.loadtxt(io.BytesIO(raw))  # g, not gal
    else:
        a = np.loadtxt(io.BytesIO(raw))/(100*G)  # gal to g
    if len(a) != count:
        raise FieldError('record', 'تعداد نمونه‌های رکورد نادرست است.')
    return title, dt, a


def gmpe(row):
    """Bindi et al. (2014), Rhyp, continuous VS30, strike slip; median PGA only."""
    m = number(row, 'mw', 'بزرگی Mw در این رابطه', 4, 7.6)
    depth = number(row, 'depth', 'عمق (km)', .01, 35)
    epi = number(row, 'epi', 'فاصله افقی (km)', 0, 300)
    vs = number(row, 'vs', 'سرعت Vs30 (m/s)', 200, 1000)
    rh = math.hypot(depth, epi)
    if not 5 <= rh < 300:
        raise FieldError('epi', f'فاصله کانونی حاصل از عمق و فاصله افقی {rh:.3f} km است؛ باید از ۵ تا کمتر از ۳۰۰ باشد.')
    r = math.hypot(rh, 4.82743)
    d = m-6.75
    mag = .217109*d-.0682563*d*d if d <= 0 else .352976*d
    dist = (-1.57821+.108218*(m-5.5))*math.log10(r)-.0000963923*(r-1)
    site = -.293242*math.log10(vs/800)
    p = 10**(4.27391+mag+dist+site-.0637639)/(100*G)
    return p, m


def synthetic(row):
    duration = number(row, 'duration', 'مدت تحریک (s)', 3, 180)
    rise = number(row, 'rise', 'زمان رشد (s)', .1, 180)
    fall = number(row, 'fall', 'زمان افت (s)', .1, 180)
    if rise+fall > duration+1e-10:
        raise FieldError('fall', 'مجموع زمان رشد و افت از مدت تحریک بیشتر است.')
    freq = number(row, 'freq', 'مرکز باند (Hz)', .4, 12)
    seed = number(row, 'seed', 'بذر تصادفی', 0, 999999999, True)
    dt = .01
    t = np.arange(round(duration/dt)+1)*dt
    env = np.sin(np.pi/2*np.minimum(1, np.minimum(t/rise, (t[-1]-t)/fall)))**2
    noise = np.random.default_rng(seed).standard_normal(len(t)+2000)
    sos = butter(3, [freq/1.7, freq*1.7], btype='bandpass', fs=1/dt, output='sos')
    x = sosfiltfilt(sos, noise)[1000:-1000]
    a = env*(x-np.average(x, weights=env))
    return f'Synthetic  /  {freq:g} Hz band center', dt, a/max(abs(a))


@dataclass
class Motion:
    title: str
    dt: float
    a: np.ndarray
    factor: float
    tag: str
    mode: str

    def __post_init__(self):
        self.t = np.arange(len(self.a))*self.dt
        self.end = float(self.t[-1])
        self.pga = float(abs(self.a).max())
        # Exact integral of the squared piecewise-linear accelerogram on each interval.
        x, y = self.a[:-1], self.a[1:]
        ia = np.cumsum((x*x+x*y+y*y)*self.dt*math.pi*G/6)
        self.arias = float(ia[-1])
        self.t5, self.t95 = np.interp([.05,.95], np.r_[0.,ia/self.arias], self.t)

    def meta(self):
        return dict(title=self.title, mode=self.mode, tag=self.tag, dt_s=self.dt,
                    n=len(self.t), duration_s=self.end, pga_g=self.pga,
                    scale=self.factor, arias_m_s=self.arias, t5_s=self.t5,
                    t95_s=self.t95, d595_s=self.t95-self.t5)

    def preview(self):
        # Preserve both extrema of every pixel bin, including very narrow peaks.
        ids = [0]
        for ix in np.array_split(np.arange(len(self.a)), min(len(self.a), 700)):
            b = self.a[ix]
            ids.extend(sorted([ix[b.argmin()], ix[b.argmax()]]))
        ids.append(len(self.t)-1)
        return dict(**self.meta(), xy=np.c_[self.t[ids], self.a[ids]].tolist())


def make_motion(row):
    mode = row.get('mode')
    target = None
    tag = 'As recorded'
    if mode == 'synth':
        title, dt, a = synthetic(row)
    elif mode == 'file':
        dt, a = imported(row.get('text', ''))
        tag, title = 'As supplied', 'Imported accelerogram'
    elif mode in ('raw', 'scaled', 'mw'):
        title, dt, a = builtin(row.get('record', 'el'))
    else:
        raise FieldError('mode', 'نوع ورودی ناشناخته است.')
    if not .001 <= dt <= .05 or not 10 <= len(a) <= 150000 or dt*(len(a)-1) > 400:
        raise FieldError('file', 'گام ۰٫۰۰۱ تا ۰٫۰۵ ثانیه، ۱۰ تا ۱۵۰۰۰۰ سطر، حداکثر ۴۰۰ ثانیه مجاز است.')
    if not np.isfinite(a).all() or not 1e-8 <= abs(a).max() <= 5:
        raise FieldError('file', 'شتاب ورودی باید متناهی، غیرصفر و بر حسب g باشد (اوج تا ۵g).')
    if mode == 'mw':
        target, mw = gmpe(row)
        tag = f'Scaled  /  Mw {mw:g} PGA proxy'
        if not .0001 <= target <= 2:
            raise FieldError('mw', f'شتاب تخمینی {target:.5g}g خارج از بازه مجاز ۰٫۰۰۰۱ تا ۲g است.')
    if mode in ('scaled','synth'):
        target = number(row, 'pga', 'شتاب هدف (g)', .0001, 2)
        tag = 'Simulated' if mode == 'synth' else 'Amplitude scaled'
    scale = float(target/abs(a).max()) if target is not None else 1.
    return Motion(title, dt, a*scale, scale, tag, mode)
