"""進行中のことを crosses/log.csv に足す。状態の列は持たず、足した記録を並べて読む。

    python log.py                        # いまの姿（解剖の予定・交配中の瓶）
    python log.py steps mosaic           # 段を探す。書き方が分からないときはこれ

    python log.py x   mosaic-pre/D1 -n 3           # 交配の瓶を 3 本立てた
    python log.py x   glia/D1 --temp 18            # 18℃ で立てた
    python log.py wp  mosaic-pre/D1 -n 5           # white pupa を 5 匹採った（0h APF）
    python log.py wp  mosaic-pre/D1 --apf 18       # 解剖は 18 時間後（既定は 22）
    python log.py dis mosaic-pre/D1                # その段の、いちばん古い待ちを閉じる

書くのは「交配」と「white pupa」の 2 つだけ。閉じるのは「済」で、閉じたい記録の at を
target に書く。選り分けや完了といった途中の段取りは追わない。

段の指し方は「/」で区切った部分一致。条件・最終遺伝型・段のどれに当ててもよく、
1 つに絞れなければ候補を出して止まる。日付は既定で今日。--at / --ago で後から書ける。

画面から入れるなら python serve.py。check.py を読むので python -I では動かない。
"""
import argparse
import csv
import sys
from datetime import datetime, timedelta
from pathlib import Path

import build_site as bs

HERE = Path(__file__).resolve().parent

# 短い呼び名 → log.csv に書く種類
ALIAS = {"x": "交配", "wp": "white pupa", "dis": "済"}
FIELDS = bs.LOG_FIELDS


def all_steps():
    """(条件id, 最終遺伝型, 段, 見出し) を全部返す。"""
    conds = bs.crosses()
    label = bs.cond_labels(conds)
    return [(c["id"], g["variant"], t["step"],
             f'{bs.where_of(label[c["id"]], g["variant"])} / {t["step"]}')
            for c in conds for g in c["gts"] for t in g["steps"]]


def find(query):
    """「/」区切りの部分一致で段を絞る。条件・最終遺伝型・段のどれに当たってもよい。"""
    parts = [x.strip().lower() for x in (query or "").split("/") if x.strip()]
    hits = []
    for s in all_steps():
        hay = [s[0].lower(), s[1].lower(), s[2].lower()]
        if all(any(q in h for h in hay) for q in parts):
            hits.append(s)
    return hits


def show_steps(hits):
    for c, v, st, w in hits:
        print(f"  {w}")
        print(f"      {c}/{v}/{st}")


def read_rows():
    if not bs.LOG.exists():
        return []
    with open(bs.LOG, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def header():
    """ファイルの見出し行。無ければ空。"""
    if not bs.LOG.exists() or bs.LOG.stat().st_size == 0:
        return []
    with open(bs.LOG, encoding="utf-8-sig", newline="") as f:
        return next(csv.reader(f), [])


def write_rows(rows):
    """まとめて書き戻す。並べ替えない（ファイルは書いた順のまま）。"""
    with open(bs.LOG, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\r\n", extrasaction="ignore")
        w.writeheader()
        w.writerows([{k: r.get(k, "") for k in FIELDS} for r in rows])


def append(row):
    """末尾に 1 行足すだけ。並べ替えないので、ファイルの順＝書いた順。

    出来事の順に並べ直すのは読む側（build_site.read_log）の仕事。こうしておくと
    「さっき書いたもの」が必ず末尾にあり、取り消しが素直になる。
    """
    now = header()
    if not now:
        write_rows([row])              # 空のファイル。見出しごと書く
        return
    if now != FIELDS:
        # 列が増減している。追記すると値がずれるので、見出しごと書き直してから足す
        write_rows(read_rows() + [row])
        return
    append_many([row])


def append_many(rows):
    """末尾にまとめて足す。1 行ずつ足すのと結果は同じ。

    瓶をまとめて片付けるときに使う。書き直しが 1 回で済み、途中で落ちても
    半端に混ざらない。
    """
    if not rows:
        return
    now = header()
    if not now:
        write_rows(rows)              # 空のファイル。見出しごと書く
        return
    if now != FIELDS:
        # 列が増減している。追記すると値がずれるので、見出しごと書き直してから足す
        write_rows(read_rows() + rows)
        return
    with open(bs.LOG, "a", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, FIELDS, lineterminator="\r\n", extrasaction="ignore")
        for row in rows:
            w.writerow({k: row.get(k, "") for k in FIELDS})


def undo(n=1):
    """いちばん後に書いた n 行を外す。返すのは外した行（書いた順）。"""
    rows = read_rows()
    if not rows:
        return []
    n = max(1, min(int(n), len(rows)))
    out = rows[-n:]
    write_rows(rows[:-n])
    return out


def days_since(day):
    return (datetime.now().date() - datetime.strptime(day, "%Y-%m-%d").date()).days


def status():
    """いまの姿。build_site が読むのと同じほぐし方を使う。"""
    now = bs.read_log(bs.crosses())
    for w in now["warn"]:
        print(f"! {w}")
    print(f"記録 {now['total']} 件")

    today = datetime.now().strftime("%Y-%m-%d")
    tomorrow = (datetime.now() + timedelta(days=1)).strftime("%Y-%m-%d")
    print(f"\n解剖の予定（既定は white pupa から {now['apf']} 時間後）")
    if not now["dissect"]:
        print("  なし")
    for d in now["dissect"]:
        day = {today: "今日", tomorrow: "明日"}.get(d["due"][:10], d["due"][:10])
        print(f"  {day:>10s} {d['due'][11:]}  {d['apf']:>3s}h  "
              f"{d['where']} / {d['step']}" + (f"  {d['n']} 匹" if d["n"] else ""))

    live = [v for v in now["vials"] if days_since(v["gone"]) < 0]
    print("\n交配中の瓶")
    if not live:
        print("  なし")
    for v in live:
        d = days_since(v["start"])
        nxt = next((m for m in v["marks"] if m["day"] > d), None)
        when = ("今日" if nxt["day"] == d else f"あと {nxt['day'] - d} 日") if nxt else ""
        print(f"  {v['start']} {d:>3d} 日目  {v['where']} / {v['step']}"
              + (f"  {v['temp']}℃" if v["temp"] != "25" else "")
              + (f"  →  {nxt['name']} {nxt['at']}（{when}）" if nxt
                 else "  →  目安は終わり"))

    if now["recent"]:
        print("\n直近の記録")
        for r in now["recent"][:10]:
            where = f'{r["where"]} / {r["step"]}' if r["step"] else r["where"]
            bits = [r["at"], r["kind"], where, r["n"], r["note"]]
            print("  " + "  ".join(x for x in bits if x))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kind", nargs="?", help="／".join(ALIAS) + " ／ steps")
    ap.add_argument("query", nargs="?", help="段の指し方。「/」区切りの部分一致")
    ap.add_argument("-n", help="数。瓶の本数・採った匹数")
    ap.add_argument("--temp", choices=("25", "18"), help="交配のときだけ。既定は 25")
    ap.add_argument("--apf", type=float,
                    help=f"white pupa のときだけ。解剖までの時間。既定は {bs.APF_H}")
    ap.add_argument("-m", "--note", default="", help="ひとこと")
    ap.add_argument("--at", help="日時。既定は今日。例 2026-12-17 10:30")
    ap.add_argument("--ago", type=float, help="何時間前か。--at の代わり")
    ap.add_argument("--no-build", action="store_true", help="サイトを作り直さない")
    a = ap.parse_args()

    if not a.kind:
        status()
        return
    if a.kind == "steps":
        hits = find(a.query)
        print(f"{len(hits)} 件")
        show_steps(hits)
        return
    if a.kind not in ALIAS:
        ap.error(f"種類は {'／'.join(ALIAS)} のどれか（{a.kind!r} は知らない）")
    if not a.query:
        ap.error("どの段のことか、「/」区切りで渡す。分からなければ python log.py steps <語>")

    hits = find(a.query)
    if not hits:
        print(f"{a.query!r} に当たる段が無い")
        sys.exit(1)
    if len(hits) > 1:
        print(f"{a.query!r} は {len(hits)} 件に当たる。もう少し絞る")
        show_steps(hits)
        sys.exit(1)
    cond, var, step, where = hits[0]
    kind = ALIAS[a.kind]

    if a.ago is not None:
        at = (datetime.now() - timedelta(hours=a.ago)).strftime("%Y-%m-%d %H:%M")
    elif a.at:
        if bs.parse_at(a.at) is None:
            ap.error(f"日時 {a.at!r} が読めない。例 2026-12-17 10:30")
        at = a.at.strip()
    elif kind == "white pupa":
        at = datetime.now().strftime("%Y-%m-%d %H:%M")   # ここだけ分が意味を持つ
    else:
        at = datetime.now().strftime("%Y-%m-%d")         # 瓶の話に時刻は要らない

    target = ""
    if kind == "済":
        # その段の、いちばん古い待ちを閉じる。画面の ✓ と同じことを端末からやる
        waiting = [d for d in bs.read_log(bs.crosses())["dissect"]
                   if (d["condition"], d["variant"], d["step"]) == (cond, var, step)]
        if not waiting:
            print(f"{where} に、閉じる待ちが無い")
            sys.exit(1)
        target = waiting[0]["picked"]

    append({"at": at, "kind": kind, "condition": cond, "variant": var, "step": step,
            "n": a.n or "", "temp": a.temp or ("25" if kind == "交配" else ""),
            "apf": (f"{a.apf:g}" if a.apf and kind == "white pupa" else ""),
            "note": a.note, "target": target})
    print(f"足した  {at}  {kind}  {where}" + (f"  {a.n}" if a.n else "")
          + (f"  （{target} を閉じた）" if target else ""))
    if kind == "white pupa":
        h = a.apf or bs.APF_H
        due = bs.parse_at(at) + timedelta(hours=h)
        print(f"        解剖は {due:%Y-%m-%d %H:%M}（{h:g} 時間後）")
    if kind == "交配":
        v = bs.vial({"at": bs.parse_at(at), "temp": a.temp or "25", "n": "", "note": "",
                     "ref": (cond, var, step), "where": where})
        for m in v["marks"]:
            print(f"        {m['at']}  {m['name']}（{m['day']} 日目）")
    if not a.no_build:
        bs.build()


if __name__ == "__main__":
    main()
