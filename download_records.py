# Copyright (c) 2026 Kayvan Doostkam | SPDX-License-Identifier: MIT
"""Optional downloads for local use. Review DATA_SOURCES.md first."""
import io
import hashlib
from urllib.request import urlopen
from zipfile import ZipFile
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sl_motion import RECORDS, ROOT, np

JMA = 'https://www.data.jma.go.jp/eqev/data/kyoshin/jishin/'
URL = {
 'el':'https://raw.githubusercontent.com/OpenSees/OpenSees/7c26b36b711664930be16e585a7daa82d6a5a918/EXAMPLES/ExampleScripts/elCentro.AT2',
 'kobe':JMA+'hyogo_nanbu/dat/H1171931.csv',
 'sendai':JMA+'110311_tohokuchiho-taiheiyouoki/data/L311E061.csv',
 'loma':'https://raw.githubusercontent.com/mowenc/Near-fault-and-far-field-ground-motion-FEMA-P695-/main/Far-Field%20Record%20Set.zip'}


def install(key):
    name, _, _, _, digest = RECORDS[key]
    path = ROOT/'records'/name
    path.parent.mkdir(exist_ok=True)
    if path.exists() and hashlib.sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest() == digest:
        return
    with urlopen(URL[key], timeout=35) as response:
        data = response.read(8000000)
    if key == 'loma':
        with ZipFile(io.BytesIO(data)) as z:
            data = z.read(name)
    if key in ('kobe', 'sendai'):
        a = np.loadtxt(io.BytesIO(data), delimiter=',', skiprows=7, usecols=0, encoding='latin1')
        buf = io.BytesIO()
        np.savetxt(buf, a, fmt='%.5f' if key == 'kobe' else '%.3f')
        data = buf.getvalue()
    data = data.replace(b'\r\n', b'\n')
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError('Source mismatch; nothing installed')
    path.write_bytes(data)


if __name__ == '__main__':
    for key in URL:
        try:
            install(key)
            print(key, 'OK')
        except Exception as error:
            print(key, 'FAILED:', error, URL[key])
