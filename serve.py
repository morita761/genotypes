"""記録を書き込むためのローカルサーバー。

    python serve.py                 # http://127.0.0.1:8765 を開く
    python serve.py --port 9000     # 口を変える
    python serve.py --no-open       # ブラウザを開かない

site/index.html をそのまま配り、POST で crosses/log.csv に 1 行足してサイトを作り直す。
記録のフォームが出るのはこのサーバー越しに開いたときだけで、index.html をそのまま
（file:// で）開けば今までどおり読むだけ。ビルドは 1 本のまま。

127.0.0.1 にしか口を開かない。同じ機械の中だけで、LAN には出さない。

    POST /api/log    1 行足す     {kind, condition, variant, step, date, time, n, temp, apf, note, target}
                     まとめて足す {rows: [上と同じものの並び]}
    POST /api/undo   直前の n 行を取り消す  {n}（既定 1）

外部ライブラリ不要。check.py と build_site.py を読むので python -I では動かない。
"""
import argparse
import importlib
import json
import os
import sys
import threading
import webbrowser
from datetime import datetime
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse

import build_site as bs
import log as lg

MAX_BODY = 512 * 1024     # まとめて片付けるときの分も入る大きさ
MAX_ROWS = 300            # 1 回でまとめて足せる上限

# 書き変わっていたら読み直す .py。順番は、読まれる側が先
WATCH = ["check", "build_site", "log"]
_MTIME = {}


def code_time(name):
    m = sys.modules.get(name)
    f = getattr(m, "__file__", None)
    return os.path.getmtime(f) if f and os.path.exists(f) else None


def reload_code():
    """コードが書き変わっていたら読み直す。

    サーバーは起動時に読んだ .py を持ち続ける。CSV は毎回読み直すが、コードは
    そうならない。動かしたまま STAGES や WINDOWS を直すと、記録するたびに
    古いコードで site/index.html が作り直され、足したはずのものが消える。
    """
    global bs, lg
    if all(_MTIME.get(n) == code_time(n) for n in WATCH):
        return False
    for n in WATCH:
        if n in sys.modules:
            importlib.reload(sys.modules[n])
        _MTIME[n] = code_time(n)
    bs, lg = sys.modules["build_site"], sys.modules["log"]
    return True


def row_from(d):
    """画面から来たものを log.csv の 1 行にする。おかしければ ValueError。"""
    kind = (d.get("kind") or "").strip()
    if kind not in bs.LOG_KINDS:
        raise ValueError(f"種類 {kind!r} は使わない（{' / '.join(bs.LOG_KINDS)}）")
    ref = tuple((d.get(k) or "").strip() for k in ("condition", "variant", "step"))
    # 交配の段か、系統を作る瓶か、呼び名だけの瓶。見分けは build_site に任せる
    if bs.log_ref(ref) is None:
        raise ValueError(f"{'/'.join(ref)} という段も系統も無い")

    date = (d.get("date") or "").strip() or datetime.now().strftime("%Y-%m-%d")
    at = f"{date} {(d.get('time') or '').strip()}".strip()
    if bs.parse_at(at) is None:
        raise ValueError(f"日時 {at!r} が読めない")

    n = (d.get("n") or "").strip()
    if n and not n.isdigit():
        raise ValueError(f"数 {n!r} は数字で")
    apf = (d.get("apf") or "").strip()
    if apf:
        try:
            if not 0 < float(apf) <= 240:
                raise ValueError
        except ValueError:
            raise ValueError(f"解剖までの時間 {apf!r} は 0 より大きい 240 以下の数で")
    temp = (d.get("temp") or "").strip()
    if temp and temp not in ("25", "18"):
        raise ValueError(f"温度 {temp!r} は 25 か 18")
    return {"at": at, "kind": kind, "condition": ref[0], "variant": ref[1],
            "step": ref[2], "n": n, "temp": temp, "apf": apf,
            "note": (d.get("note") or "").strip(),
            "target": (d.get("target") or "").strip()}


class Handler(SimpleHTTPRequestHandler):
    """site/ を配り、POST だけ自分で受ける。"""

    lock = threading.Lock()      # 書き込みと作り直しは 1 件ずつ

    def end_headers(self):
        """作り直したものを必ず読ませる。ブラウザに溜め込ませない。"""
        self.send_header("Cache-Control", "no-store, must-revalidate")
        super().end_headers()

    def send_head(self):
        """304 を返さない。作り直した index.html が古いまま出ると困る。"""
        del self.headers["If-Modified-Since"]
        return super().send_head()

    def log_message(self, fmt, *args):
        if self.command == "POST":        # GET は黙る。書いたときだけ 1 行出す
            sys.stderr.write(f"  {self.path} {fmt % args}\n")

    def reply(self, code, obj):
        body = json.dumps(obj, ensure_ascii=False).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def from_here(self):
        """よその頁から叩かれて書かれないようにする。

        127.0.0.1 に開いていても、ブラウザで開いている別のサイトからは叩ける。
        独自ヘッダ（素の form では付けられない）と Origin の 2 つで断る。
        """
        if self.headers.get("X-Genotypes") != "1":
            return False
        origin = self.headers.get("Origin")
        if origin is None:
            return True
        host = urlparse(origin).hostname
        return host in ("127.0.0.1", "localhost", "::1")

    def do_POST(self):
        if not self.from_here():
            return self.reply(403, {"ok": False, "error": "よそからの書き込みは受けない"})
        try:
            size = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            size = 0
        if size > MAX_BODY:
            return self.reply(413, {"ok": False, "error": "送られたものが大きすぎる"})
        try:
            d = json.loads(self.rfile.read(size) or b"{}")
        except (ValueError, UnicodeDecodeError):
            return self.reply(400, {"ok": False, "error": "中身が読めない"})

        with self.lock:
            try:
                if reload_code():
                    print("  コードが変わっていたので読み直した")
                if self.path == "/api/log":
                    # 1 件でも、まとめてでも。どちらも書き直しは 1 回
                    many = d.get("rows")
                    if many is None:
                        many = [d]
                    elif not isinstance(many, list) or not many:
                        raise ValueError("rows は 1 つ以上の並びで")
                    elif len(many) > MAX_ROWS:
                        raise ValueError(f"1 回に書けるのは {MAX_ROWS} 件まで")
                    rows = [row_from(x) for x in many]   # 1 つでも駄目なら書かない
                    lg.append_many(rows)
                    r0 = rows[0]
                    msg = (f"{r0['at']} {r0['kind']} "
                           f"{r0['condition']}/{r0['variant']}/{r0['step']}"
                           + (f" ほか {len(rows) - 1} 件" if len(rows) > 1 else ""))
                elif self.path == "/api/undo":
                    gone = lg.undo(d.get("n") or 1)
                    if not gone:
                        return self.reply(400, {"ok": False, "error": "取り消す記録が無い"})
                    msg = (f"取り消した {gone[0].get('at')} {gone[0].get('kind')}"
                           + (f" ほか {len(gone) - 1} 件" if len(gone) > 1 else ""))
                else:
                    return self.reply(404, {"ok": False, "error": "そんな口は無い"})
                bs.build()
            except ValueError as e:
                return self.reply(400, {"ok": False, "error": str(e)})
            except Exception as e:                       # noqa: BLE001
                return self.reply(500, {"ok": False, "error": f"{type(e).__name__}: {e}"})
        self.reply(200, {"ok": True, "message": msg})


class Server(ThreadingHTTPServer):
    """同じ口を 2 つのサーバーが掴めないようにする。

    Windows は SO_REUSEADDR を「相乗り可」の意味に取るので、既定のままだと
    古いサーバーが生きたまま 2 つ目が起動でき、どちらが応えるか分からなくなる。
    """

    allow_reuse_address = False


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--no-open", action="store_true", help="ブラウザを開かない")
    a = ap.parse_args()

    for n in WATCH:                             # いまのコードの日時を覚えておく
        _MTIME[n] = code_time(n)
    bs.build()                                  # 配る前に最新にしておく
    root = str(bs.OUT.parent)
    try:
        srv = Server(("127.0.0.1", a.port), partial(Handler, directory=root))
    except OSError:
        sys.exit(f"口 {a.port} はもう使われている。"
                 f"先のサーバーを止めるか --port で別の番号にする")
    url = f"http://127.0.0.1:{a.port}/"
    print(f"\n{url}  （{root} を配っています。止めるのは Ctrl+C）")
    if not a.no_open:
        webbrowser.open(url)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\n止めました")
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
