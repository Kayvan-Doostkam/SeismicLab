# Copyright (c) 2026 Kayvan Doostkam | SPDX-License-Identifier: MIT
"""Spyder: open this file and press F5."""
import sys, json, webbrowser, traceback, shutil
from pathlib import Path
from datetime import datetime
from http.server import HTTPServer, BaseHTTPRequestHandler
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import sl_engine as e
from download_records import install
import sl_motion as m


def run(row, progress=lambda *args: None):
    motion=m.make_motion(row)
    if row.get('preview'):
        return motion.preview()
    speed=m.number(row,'speed','سرعت نمایش',.25,30)
    folder=ROOT/'results'/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    folder.mkdir(parents=True)
    shutil.copy(ROOT/'stories.csv',folder)
    info=dict(inputs={k:v for k,v in row.items() if k!='text'},motion=motion.meta())
    (folder/'run.json').write_text(json.dumps(info,indent=2),encoding='utf8')
    m.np.savetxt(folder/'motion.csv',m.np.c_[motion.t,motion.a],delimiter=',',header='time_s,ag_g',comments='')
    review=e.export(motion,folder,row['view'],row['video'],speed,progress)
    progress(99,'verify')
    outputs='run.json stories.csv motion.csv story_results.csv events.csv checks.txt A_history.csv B_history.csv C_history.csv peak_frame.png peak_drift.png'.split()
    if row['video']: outputs.append('comparison.mp4')
    for name in outputs:
        if not (folder/name).stat().st_size: raise IOError('Empty output: '+name)
    (folder/'READY.txt').write_text('Complete. See checks.txt before interpreting results.')
    print(folder)
    return dict(folder=str(folder),review=review)


class Panel(BaseHTTPRequestHandler):
    def send(self,data,kind='application/json'):
        self.send_response(200)
        self.send_header('Content-Type',kind)
        self.send_header('Content-Length',str(len(data)))
        self.end_headers(); self.wfile.write(data)

    def do_GET(self):
        if self.path=='/': self.send((ROOT/'panel.html').read_bytes(),'text/html; charset=utf-8')
        elif self.path=='/font': self.send((ROOT/'assets/Vazirmatn.ttf').read_bytes(),'font/ttf')
        elif self.path=='/records':
            status = {}
            for key in m.RECORDS:
                try:
                    m.builtin(key)
                    status[key] = True
                except (OSError, ValueError, m.FieldError):
                    status[key] = False
            self.send(json.dumps(status).encode())
        elif self.path in ('/LICENSE','/README.md','/README_FA.txt','/DATA_SOURCES.md'):
            self.send((ROOT/self.path[1:]).read_bytes(),'text/plain; charset=utf-8')
        else: self.send_error(404)

    def do_POST(self):
        if self.headers.get('Origin')!=self.server.url or self.path not in ('/run','/exit','/install'):
            return self.send_error(403)
        if self.path=='/exit':
            self.server.done=True
            return self.send(b'{}')
        size=int(self.headers.get('Content-Length',0))
        if size>12000000: return self.send_error(413)
        row=json.loads(self.rfile.read(size))
        if self.path=='/install':
            key=row.get('key')
            if key not in m.RECORDS: return self.send_error(400)
            try:
                install(key)
                m.builtin(key)
                return self.send(b'{}')
            except Exception as exc:
                return self.send(json.dumps({'error':str(exc)}).encode())
        streaming=not row.get('preview')
        last=-1
        def emit(obj):
            self.wfile.write(json.dumps(obj).encode()+b'\n')
            self.wfile.flush()
        def progress(percent,stage):
            nonlocal last
            if percent>last:
                last=percent
                emit(dict(percent=percent,stage=stage))
        if streaming:
            self.send_response(200)
            self.send_header('Content-Type','application/x-ndjson')
            self.end_headers()
            progress(1,'input')
        try: data=run(row,progress)
        except m.FieldError as exc: data=dict(error=str(exc) if row.get('lang')=='fa' else exc.english,field=exc.field)
        except Exception as exc:
            traceback.print_exc(); data=dict(error=str(exc) or type(exc).__name__)
        if streaming: emit(data)
        else: self.send(json.dumps(data).encode())


if __name__=='__main__':
    with HTTPServer(('127.0.0.1',0),Panel) as server:
        server.done=False
        server.url=f'http://127.0.0.1:{server.server_port}'
        print(server.url,flush=True)
        webbrowser.open(server.url)
        while not server.done: server.handle_request()
