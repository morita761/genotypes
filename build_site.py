"""inventory.csv と crosses/ から、見るための 1 枚の HTML を作る。

    python build_site.py          # site/index.html を作る
    python build_site.py --open   # 作ってからブラウザで開く

中身は check.py の解決結果そのまま（染色体ごとの部品・挿入サイト・位置・警告）なので、
ここでは何も判断しない。CSV を直したら作り直す。外部ライブラリ不要。
"""
import argparse
import csv
import json
import sys
import webbrowser
from datetime import datetime, timedelta
from pathlib import Path

import check as ck

HERE = Path(__file__).resolve().parent
OUT = HERE / "site" / "index.html"
CROSSES = HERE / "crosses"
LOG = CROSSES / "log.csv"
# log.csv の列。target は「済」が、どの記録を閉じるかを指す
LOG_FIELDS = ["at", "kind", "condition", "variant", "step", "n", "temp",
              "apf", "note", "target"]

# 記録の種類。これだけ。選り分けや完了といった段取りは追わない
LOG_KINDS = ["交配", "white pupa", "済"]
# 系統を作る瓶の「段」。log.csv には何を書いてもよく、画面で選べるのがこれだけ
STOCK_STEPS = ["ストック化", "クミカエ", "ホモ化", "バランサー付け", "増やし"]

# white pupa（0h APF）から解剖までの時間。記録ごとに変えられる。これは既定値
APF_H = 22

# 25℃ で、瓶を立てた日から何日目か。日取りの目安を出すためだけのもの
STAGES = [("幼虫が這い出す", 5), ("white pupa", 7), ("羽化", 10),
          ("解剖できる成虫", 14), ("親を捨てる", 18)]
# 系統を作る瓶では出さない目安。解剖しないので、その日取りは要らない。
# 羽化が分かればよく、余計な目安があると見に行く日が埋もれる
STOCK_SKIP = {"white pupa", "解剖できる成虫"}
COLD = 2.2          # 18℃ はおよそ 2 倍かかる
VIAL_KEEP = 14      # 最後の目安から何日で一覧から消すか

# 瓶からカレンダーに入れる「採りに行く期間」。STAGES の名前 → 25℃ で何日間。
# ここに書いたものだけ ics に出る。18℃ では目安と同じだけ伸ばす
WINDOWS = {"white pupa": 2, "羽化": 5}


def split_parts(names, sites, poss):
    """「A, B」「s1; s2」「p1; p2」を [{name, site, pos}] に戻す。"""
    ns = [x.strip() for x in (names or "").split(",") if x.strip()]
    ss = [x.strip() for x in (sites or "").split(";")]
    ps = [x.strip() for x in (poss or "").split(";")]
    out = []
    for i, n in enumerate(ns):
        s = ss[i] if i < len(ss) else ""
        p = ps[i] if i < len(ps) else ""
        out.append({"name": n, "site": "" if s in ("?", "") else s,
                    "pos": "" if p in ("?", "") else p})
    return out


def inventory():
    rows = ck.read_csv(ck.INVENTORY)
    resolver = ck.Resolver(ck.numbers_in([r["genotype"] for r in rows]))
    out = []
    for r in rows:
        o, warn, interp = ck.resolve_row(r, resolver)
        arms = {}
        for a in ("2", "3", "4"):
            arms[a] = {"parts": split_parts(o.get("chr" + a), o.get("site" + a), o.get("pos" + a)),
                       "bal": o.get("bal" + a, "")}
        out.append({
            "id": o["id"], "label": o["label"], "admin_label": o["admin_label"],
            "genotype": o["genotype"], "X": o["X"], "arms": arms,
            "unplaced": o.get("unplaced", ""), "sources": o.get("sources", ""),
            "recombinant": o.get("recombinant", ""), "notes": r.get("notes", ""),
            "stocked": (r.get("stocked") or "済").strip(),
            "made_by": r.get("made_by", ""), "warn": warn, "interp": interp,
        })
    return out


def site_positions():
    """挿入サイト → 番地（2L 25C6 5.11 Mb）。bdsc_stocks.csv の site/position 列の最頻値。
    部品ごとの position が空でも、サイトが分かれば番地を出せるようにするため。"""
    cnt = {}
    for r in ck.read_csv(ck.BDSC_STOCKS):
        sites = [x.strip() for x in (r.get("site") or "").split(";")]
        poss = [x.strip() for x in (r.get("position") or "").split(";")]
        for i, site in enumerate(sites):
            pos = poss[i] if i < len(poss) else ""
            if site and site != "?" and pos and pos != "?":
                cnt.setdefault(site, {}).setdefault(pos, 0)
                cnt[site][pos] += 1
    return {k: max(v, key=v.get) for k, v in cnt.items()}


def read(path):
    if not path.exists():
        return []
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


# 交配はこの 3 つのプロジェクトに分かれる。並べる順もこれ
PROJECTS = ["PCP", "Rewiring", "Connectomics"]


def step_key(t):
    """D1-1, D1-2, D2, D3 の順。D が同じものは同じ日に立てられる。"""
    n = (t["step"] or "D0").lstrip("Dd").split("-")
    try:
        return (int(n[0]), int(n[1]) if len(n) > 1 else 1)
    except ValueError:
        return (0, 0)


def crosses():
    """条件 → 最終遺伝型 → 掛け合わせ の 3 段にして返す。"""
    conds = read(CROSSES / "conditions.csv")
    gts = read(CROSSES / "genotypes.csv")
    steps = read(CROSSES / "steps.csv")
    for g in gts:
        g["steps"] = sorted((t for t in steps if t["condition"] == g["condition"]
                             and t["variant"] == g["variant"]),
                            key=step_key)
    for c in conds:
        c["gts"] = [g for g in gts if g["condition"] == c["id"]]
    conds.sort(key=lambda c: int(c.get("order") or 0))
    return conds


NEED_F = 10   # 1 回の交配に取るバージンの既定数


def stock_names():
    """系統作りの瓶が指せる先。

    log.csv の condition に INV の id を書くと、交配の段ではなく
    「その系統を作っている瓶」になる。最終遺伝型の欄は空にする。
    """
    return {r["id"]: (r["label"] or r["admin_label"] or r["id"])
            for r in ck.read_csv(ck.INVENTORY)}


def log_ref(ref, conds=None):
    """log.csv の (条件, 最終遺伝型, 段) が何を指しているか。

(種類, 見出し, 呼び名) を返す。どれにも当たらなければ None。指せるのは 3 通り。

    ・ 段      … 条件の欄が conditions.csv の id
    ・ 系統    … 条件の欄が inventory.csv の id。最終遺伝型は空。系統を作る瓶
    ・ 呼び名  … 条件の欄が空で、最終遺伝型の欄が呼び名

    3 つめは、実験ノートから写した中間の交配のため。最終的な系統にならない
    ものを inventory.csv に足すと手持ちの一覧が濁るので、記録の中だけで名を持つ。
    """
    conds = crosses() if conds is None else conds
    if ref in {(c["id"], g["variant"], t["step"])
               for c in conds for g in c["gts"] for t in g["steps"]}:
        title = cond_labels(conds).get(ref[0], ref[0])
        return "段", title, where_of(title, ref[1])
    stocks = stock_names()
    if ref[0] in stocks and not ref[1]:
        return "系統", stocks[ref[0]], f"系統を作る ・ {stocks[ref[0]]}"
    if not ref[0] and ref[1]:
        return "呼び名", ref[1], ref[1]
    return None


def where_of(title, variant):
    """条件の呼び名と最終遺伝型の名前を繋ぐ。名前が空なら呼び名だけ。

    条件に最終遺伝型が 1 つしか無いときは、名前が働かないので空にしてある。
    そのまま繋ぐと「Side only・」と尻尾が残る。括弧の中は補足なので落とす。
    """
    v = (variant or "").split("（")[0].strip()
    return f"{title}・{v}" if v else title


def cond_labels(conds):
    """条件の短い呼び名。conditions.csv の label を使い、空なら今までどおり。

    label は実験そのものの呼び名（Cas9 Fz、mosaic fz-Fz など）。手で書く。
    空のときは name が本体で、name が重なるものだけ pair で呼ぶ。Connectomics は
    3 条件とも name が「強制シナプス形成」なので pair（MBON07 → PPL106）が本体。
    逆に Rewiring は 15 条件とも pair が同じなので name でないと区別が付かない。
    """
    dup = {c["name"] for c in conds if [x["name"] for x in conds].count(c["name"]) > 1}
    return {c["id"]: (c.get("label") or
                      ((c["pair"] or c["id"]) if c["name"] in dup else c["name"]))
            for c in conds}


def parse_at(s):
    """「2026-12-17 10:30」「2026-12-17T10:30」「2026-12-17」を受ける。"""
    s = (s or "").strip().replace("T", " ")
    for f in ("%Y-%m-%d %H:%M", "%Y-%m-%d %H%M", "%Y-%m-%d"):
        try:
            return datetime.strptime(s, f)
        except ValueError:
            pass
    return None


def vial(r):
    """交配の瓶 1 本。立てた日から先の目取りを並べる。

    温度でまるごと伸び縮みするだけの、粗い目安。正確さより、いつ見に行くかが分かること。
    """
    k = COLD if r["temp"] == "18" else 1.0
    # 系統を作る瓶は解剖しない。white pupa と解剖の目安は出さない
    stages = ([x for x in STAGES if x[0] not in STOCK_SKIP]
              if r["about"] == "系統" else STAGES)
    marks = []
    for name, d in stages:
        day = round(d * k)
        marks.append({"name": name, "day": day,
                      "at": (r["at"] + timedelta(days=day)).strftime("%Y-%m-%d"),
                      # 採りに行く期間。0 ならカレンダーに出さない
                      "win": round(WINDOWS[name] * k) if name in WINDOWS else 0})
    return {"about": r["about"],
            "where": r["where"], "title": r["title"], "step": r["ref"][2],
            "condition": r["ref"][0], "variant": r["ref"][1],
            "start": r["at"].strftime("%Y-%m-%d"), "temp": r["temp"] or "25",
            # ✓ で閉じるときの鍵。white pupa と同じ形にそろえる
            "key": r["at"].strftime("%Y-%m-%d %H:%M"),
            "n": r["n"], "note": r["note"], "marks": marks,
            "gone": (r["at"] + timedelta(days=marks[-1]["day"] + VIAL_KEEP)
                     ).strftime("%Y-%m-%d")}


def read_log(conds):
    """crosses/log.csv を読み、解剖の予定と交配中の瓶にほぐす。

    記録は足すだけ。状態の列は持たず、並べ直して読む。閉じるのは「済」1 種類で、
    target にその記録の at を書く。
    """
    rows, warn = [], []
    for i, r in enumerate(read(LOG), 2):   # 2 行目から（1 行目は見出し）
        at, kind = parse_at(r.get("at")), (r.get("kind") or "").strip()
        ref = (r.get("condition", "").strip(), r.get("variant", "").strip(),
               r.get("step", "").strip())
        if at is None:
            warn.append(f"log.csv {i} 行目: 日時 {r.get('at')!r} が読めない")
            continue
        if kind not in LOG_KINDS:
            warn.append(f"log.csv {i} 行目: 種類 {kind!r} は使わない"
                        f"（{' / '.join(LOG_KINDS)}）")
            continue
        got = log_ref(ref, conds)
        if got is None:
            warn.append(f"log.csv {i} 行目: {'/'.join(ref)} "
                        f"という段も系統も無い")
            continue
        about, title, where = got
        apf = (r.get("apf") or "").strip()
        if apf:
            try:
                apf = float(apf)
                if not 0 < apf <= 240:
                    raise ValueError
            except ValueError:
                warn.append(f"log.csv {i} 行目: 解剖までの時間 {apf!r} は "
                            f"0 より大きい 240 以下の数で")
                continue
        rows.append({"at": at, "kind": kind, "ref": ref,
                     "apf": apf if apf else APF_H,
                     "target": (r.get("target") or "").strip(),
                     "temp": (r.get("temp") or "").strip(),
                     # 時刻まで書いてあったか。日付だけの記録に 00:00 を足して見せない
                     "timed": len((r.get("at") or "").strip()) > 10,
                     "n": (r.get("n") or "").strip(),
                     "note": (r.get("note") or "").strip(),
                     "about": about, "title": title, "where": where})
    rows.sort(key=lambda r: r["at"])      # ファイルは書いた順。読むときに出来事の順へ

    closed = {(r["ref"], r["target"]) for r in rows if r["kind"] == "済" and r["target"]}
    dissect, vials = [], []
    for r in rows:
        if (r["ref"], r["at"].strftime("%Y-%m-%d %H:%M")) in closed:
            continue                      # ✓ が付いている
        if r["kind"] == "white pupa":
            due = r["at"] + timedelta(hours=r["apf"])
            dissect.append({"where": r["where"], "title": r["title"],
                            "step": r["ref"][2],
                            "condition": r["ref"][0], "variant": r["ref"][1],
                            "picked": r["at"].strftime("%Y-%m-%d %H:%M"),
                            "due": due.strftime("%Y-%m-%d %H:%M"),
                            "apf": f"{r['apf']:g}",
                            "n": r["n"], "note": r["note"]})
        elif r["kind"] == "交配":
            vials.append(vial(r))
    dissect.sort(key=lambda d: d["due"])
    vials.sort(key=lambda v: v["start"], reverse=True)

    def out(r):
        return {"at": r["at"].strftime("%Y-%m-%d %H:%M" if r["timed"] else "%Y-%m-%d"),
                "kind": r["kind"], "where": r["where"], "step": r["ref"][2],
                "n": r["n"], "note": r["note"]}

    return {"dissect": dissect, "vials": vials, "apf": APF_H, "windows": WINDOWS,
            "recent": [out(r) for r in reversed(rows)][:40],
            "total": len(rows), "warn": warn}


def virgins(conds, names, stocked):
    """母に立つものを集める。系統の瓶・交配の瓶・まだ無いもの の 3 つに分ける。

    """
    out = {}
    # 「D2 の子」は、その段でできる遺伝型そのもの。名前の代わりにそれを出す
    made = {(c["id"], g["variant"], t["step"]): t["result"]
            for c in conds for g in c["gts"] for t in g["steps"]}
    # 親は id でも呼び名でも書かれているので、どちらからも引けるようにする
    geno = {}
    for r in ck.read_csv(ck.INVENTORY):
        for k in (r["id"], r["label"].strip(), r["admin_label"].strip()):
            if k:
                geno.setdefault(k, r["genotype"])

    def homo_note(t, cid, var):
        """注記のホモ指定が、母と父のどちらに掛かるか分かるなら付けて返す。"""
        n = t["notes"]
        if "ホモ" not in n:
            return ""
        part = n.split(" の第")[0] if " の第" in n else ""
        if not part:
            return n

        def gt(who):
            # 「D2 の子」のような親は、その段でできる遺伝型を見る
            if who in geno:
                return geno[who]
            if who.endswith("の子"):
                return made.get((cid, var, who[:-3].strip()), "")
            return ""

        if part in gt(t["mother"]):
            return "♀ " + n
        if part in gt(t["father"]):
            return "♂ " + n
        return n
    picks = []           # どちらから採ってもよい段。選んでから採る
    label = cond_labels(conds)
    for c in conds:
        for g in c["gts"]:
            if g["status"] in ("保留", "組めない"):
                continue
            title = label[c["id"]]
            w = where_of(title, g["variant"])
            for t in g["steps"]:
                need = int(t["need_f"] or NEED_F)
                homo = homo_note(t, c["id"], g["variant"])
                # 入れ替え可なら、母にも父にもバージンが立ちうる
                sides = [t["mother"], t["father"]] if t["swap"] else [t["mother"]]
                if t["swap"]:
                    picks.append({"where": w, "step": t["step"],
                                  "need": need, "homo": homo,
                                  "sides": [names.get(x, x) for x in sides]})
                for i, who in enumerate(sides):
                    st = stocked.get(who, "")
                    kind = ("stock" if st == "済" else
                            "making" if st else
                            "bottle" if who.endswith("の子") else "none")
                    # 交配の瓶は条件・最終遺伝型・段ごとに別物。まとめないよう id で引く。
                    # 系統名のものは条件をまたいで同じ瓶
                    key = (c["id"], g["variant"], who) if kind == "bottle" else who
                    if kind == "bottle":
                        name = made.get((c["id"], g["variant"], who[:-3].strip()), who)
                        sub = f"{w} の {who}"
                    else:
                        name, sub = names.get(who, who), ""
                    e = out.setdefault(key, {"name": name, "sub": sub, "kind": kind,
                                             "need": 0, "opt": 0, "steps": []})
                    e["opt" if t["swap"] else "need"] += need
                    other = sides[1 - i] if t["swap"] else ""
                    e["steps"].append({"where": w,
                                       "step": t["step"], "need": need,
                                       "instead": names.get(other, other),
                                       "homo": homo})
    order = {"stock": 0, "bottle": 1, "making": 2, "none": 3}
    # 必ず採るものが先。全部「どちらでもよい」ものは後ろに回す
    rows = sorted(out.values(),
                  key=lambda e: (order[e["kind"]], e["need"] == 0, -e["need"], -e["opt"]))
    picks.sort(key=lambda p: (p["where"], p["step"]))
    return rows, picks


def build():
    cr = crosses()
    projects = PROJECTS + sorted({c.get("project", "") for c in cr} - set(PROJECTS) - {""})
    names = {r["id"]: (r["label"] or r["admin_label"] or r["id"])
             for r in ck.read_csv(ck.INVENTORY)}
    # 瓶がまだ無いものは、バージン取りでも「系統」として扱わない
    stocked = {r["id"]: (r.get("stocked") or "済").strip()
               for r in ck.read_csv(ck.INVENTORY)}
    now = read_log(cr)
    vrows, vpicks = virgins(cr, names, stocked)
    data = {"inventory": inventory(), "conditions": cr, "sites": site_positions(),
            "projects": projects, "names": names, "labels": cond_labels(cr),
            "virgins": vrows, "picks": vpicks, "now": now,
            "stockSteps": STOCK_STEPS}
    html = TEMPLATE.replace("/*DATA*/", json.dumps(data, ensure_ascii=False))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(html, encoding="utf-8")
    inv = data["inventory"]
    bad = sum(len(r["warn"]) for r in inv)
    by = "、".join(f"{k} {sum(1 for p in cr if p.get('project') == k)}"
                  for k in projects)
    note = (f" / 記録 {now['total']} 件" if now["total"] else "")
    print(f"{len(inv)} 系統 / 交配 {len(cr)} 件（{by}）{note} / 警告 {bad} 件 -> {OUT}")
    for w in now["warn"]:
        print(f"  ! {w}")
    return OUT


TEMPLATE = r"""<!DOCTYPE html>
<html lang="ja">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>系統と交配</title>
<style>
:root{
  --bg:#faf9f7; --card:#fff; --ink:#1c1b19; --mute:#6b6760; --line:#e4e0d9;
  --accent:#8c5a2b; --warn:#b4472a; --ok:#3f7a52; --chip:#f1ece4;
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
  font:15px/1.65 "Hiragino Kaku Gothic ProN","Yu Gothic",Meiryo,system-ui,sans-serif}
header{position:sticky;top:0;z-index:5;background:rgba(250,249,247,.93);
  backdrop-filter:blur(8px);border-bottom:1px solid var(--line)}
.wrap{max-width:1180px;margin:0 auto;padding:0 20px}
header .wrap{display:flex;align-items:baseline;gap:16px;min-height:58px;flex-wrap:nowrap}
h1{font-size:17px;margin:0;letter-spacing:.04em;white-space:nowrap}
nav{display:flex;gap:4px;margin-left:auto;flex:0 0 auto}
nav button{font:inherit;font-size:14px;border:0;background:none;color:var(--mute);
  padding:7px 13px;border-radius:999px;cursor:pointer;white-space:nowrap}
nav button.on{background:var(--ink);color:#fff}
.proj{font:inherit;font-size:13px;border:1px solid var(--line);background:#fff;color:var(--mute);
  padding:5px 14px;border-radius:999px;cursor:pointer}
.proj.on{background:var(--ink);border-color:var(--ink);color:#fff}
main{padding:26px 0 70px}
.sub{color:var(--mute);font-size:13px}
header .sub{white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.tools{display:flex;gap:10px;align-items:center;margin:0 0 16px}
input[type=search]{font:inherit;padding:8px 12px;border:1px solid var(--line);
  border-radius:8px;background:#fff;width:300px}
label.cb{font-size:13px;color:var(--mute);display:flex;gap:5px;align-items:center;cursor:pointer}
.tools select{font:inherit;font-size:13px;padding:7px 10px;border:1px solid var(--line);
  border-radius:8px;background:#fff;color:var(--ink);cursor:pointer}
.tools input[type=search]{width:260px}
/* たたんだ瓶。帯と目取りを伏せて、見出しと「つぎは」だけ残す */
.ev.flat .bar,.ev.flat .marks{display:none}
.ev.flat{padding-bottom:10px}
table{width:100%;border-collapse:collapse;background:var(--card);
  border:1px solid var(--line);border-radius:10px;overflow:hidden}
th,td{text-align:left;padding:7px 12px;border-bottom:1px solid var(--line);vertical-align:top}
td{font-size:14px}
th{font-size:12px;color:var(--mute);font-weight:600;background:#f6f3ee;white-space:nowrap}
tr:last-child td{border-bottom:0}
tbody tr{cursor:pointer}
tbody tr:hover{background:#fdfbf7}
tbody tr.sel{background:#f6efe4}
td.id{font-variant-numeric:tabular-nums;color:var(--mute);white-space:nowrap}
.lab{font-weight:600}
.part{display:block;overflow-wrap:anywhere}
.site{color:var(--accent);font-size:12px;white-space:nowrap}
.bal{color:var(--mute)}
.chip{display:inline-block;font-size:11px;padding:1px 8px;border-radius:999px;
  background:var(--chip);color:var(--mute);white-space:nowrap}
.chip.w{background:#fbe9e4;color:var(--warn)}
.chip.ok{background:#e7f1e9;color:var(--ok)}
.scroll{overflow-x:auto}
.scroll table{min-width:840px}
.gt2{font-family:ui-monospace,"SFMono-Regular",Consolas,monospace;font-size:12px;
  line-height:1.6;white-space:pre-wrap;overflow-wrap:anywhere;min-width:360px}
.arm{color:var(--mute);font-family:inherit}
.sec{margin:26px 0 10px;display:flex;align-items:baseline;gap:10px}
.sec h2{font-size:15px;margin:0}
.sec .pair{color:var(--mute);font-size:13px}
.cond{display:flex;align-items:center;gap:10px 12px;flex-wrap:wrap;padding:12px 14px;
  border:1px solid var(--line);border-radius:10px;background:var(--card);cursor:pointer;
  margin-bottom:8px}
.cond:hover{border-color:var(--accent)}
.cond.on{border-color:var(--accent);border-bottom-left-radius:0;border-bottom-right-radius:0;
  margin-bottom:0}
.ct{font-weight:600;flex:1 1 240px;min-width:200px}
.ct .kindsub{font-weight:400;color:var(--mute);font-size:12.5px;display:block}
.cs{display:flex;gap:6px;flex-wrap:wrap;justify-content:flex-end;flex:1 1 auto}
.gts{margin:0 0 14px;padding:4px 14px 10px 16px;border:1px solid var(--accent);border-top:0;
  border-bottom-left-radius:10px;border-bottom-right-radius:10px;background:#fbf9f5}
.gt1{padding:12px 0;border-top:1px solid var(--line)}
.gt1:first-child{border-top:0}
.gh{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-bottom:8px}
.vn{font-weight:600;font-size:13.5px;margin-right:4px}
.more{font:inherit;font-size:12px;color:var(--accent);background:none;border:0;
  cursor:pointer;padding:6px 0 0}
.more:hover{text-decoration:underline}
.meta{display:flex;flex-wrap:wrap;gap:8px;margin:10px 0}
.gt{font-family:ui-monospace,"SFMono-Regular",Consolas,monospace;font-size:12.5px;
  background:#f6f3ee;border-radius:8px;padding:10px 12px;overflow-x:auto;white-space:pre-wrap;
  line-height:1.8}
.k{color:var(--mute);font-size:12px;margin:14px 0 4px;letter-spacing:.06em}
.warn{color:var(--warn)}
.note{color:var(--mute);font-size:13px}
aside{position:fixed;top:0;right:0;width:min(520px,94vw);height:100%;background:#fff;
  border-left:1px solid var(--line);box-shadow:-18px 0 40px rgba(0,0,0,.07);
  padding:22px 24px 60px;overflow-y:auto;transform:translateX(102%);
  transition:transform .18s ease;z-index:9}
aside.open{transform:none}
aside .x{position:absolute;top:14px;right:18px;border:0;background:none;font-size:22px;
  color:var(--mute);cursor:pointer;line-height:1}
.armrow{display:grid;grid-template-columns:52px 1fr;gap:10px;padding:7px 0;
  border-bottom:1px solid var(--line)}
.armrow b{color:var(--mute);font-weight:600;font-size:13px}
dl{margin:0;display:grid;grid-template-columns:auto 1fr;gap:4px 14px;font-size:13px}
dt{color:var(--mute)}
dd{margin:0}
.steps{width:100%;border-collapse:collapse;font-size:13px;margin-top:6px}
.steps th,.steps td{padding:7px 9px;border:1px solid var(--line);background:#fff}
.steps th{background:#f6f3ee}
.steps td:first-child{text-align:center;color:var(--mute);width:34px}
.steps .pn{font-weight:600}
.steps .pn{min-width:150px}
.steps .either{color:var(--mute);font-weight:400;white-space:nowrap}
.vrow .steps .vn2{white-space:nowrap;font-weight:600;text-align:right;width:56px}
.vrow .steps .either{white-space:normal;display:block;font-size:12px;margin-top:2px}
.vrow .steps .homo{color:var(--warn);font-size:12px;margin-top:2px}
.chip.o{background:none;border:1px dashed var(--line);color:var(--mute)}
.vn2.opt{color:var(--mute);font-weight:400}
.prow{display:flex;gap:10px;align-items:flex-start;
  padding:9px 2px;border-top:1px solid var(--line)}
.prow:first-child{border-top:0}
.pmain{flex:1 1 auto;min-width:0}
.pn3{flex:0 0 auto;white-space:nowrap;font-size:13px;color:var(--mute)}
.prow .pw{color:var(--mute);font-size:12px;margin-bottom:3px}
.prow .pill{font-size:13px;font-weight:600;padding:1px 0 1px 15px;
  position:relative;overflow-wrap:anywhere}
.prow .pill::before{content:"";position:absolute;left:1px;top:8px;width:6px;height:6px;
  border:1px solid var(--mute);border-radius:50%}
.prow .homo{color:var(--warn);font-size:12px;margin-top:2px}
tr.todo .lab{color:var(--mute)}
.chip.s1{background:none;border:1px solid var(--accent);color:var(--accent)}
.chip.s2{background:none;border:1px dashed var(--mute);color:var(--mute)}
.sec h2 .lnk{margin-left:10px;font-weight:400}
.gt2.inl{display:inline;font-size:12.5px;min-width:0}
.vrow .steps td:last-child{white-space:nowrap;text-align:right;vertical-align:top}
.steps td:first-child{font-variant-numeric:tabular-nums;white-space:nowrap}
.steps .gt2{min-width:0;font-size:11.5px;line-height:1.55}
.vrow{background:var(--card);border:1px solid var(--line);border-radius:10px;
  padding:12px 14px;margin-bottom:8px}
.vhead{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-bottom:6px;
  cursor:pointer;user-select:none}
.vrow:hover{border-color:var(--accent)}
.vhead:focus-visible{outline:2px solid var(--accent);outline-offset:3px;border-radius:6px}
.caret{flex:0 0 auto;width:9px;height:9px;border-right:2px solid var(--mute);
  border-bottom:2px solid var(--mute);transform:rotate(-45deg);margin-right:2px;
  transition:transform .12s}
.vrow.open .caret{transform:rotate(45deg)}
.vrow:not(.open) .steps{display:none}
.vrow.open{margin-bottom:6px}
.lnk{background:none;border:0;color:var(--mute);font:inherit;font-size:12px;
  cursor:pointer;padding:0 4px;text-decoration:underline;text-underline-offset:2px}
.lnk:hover{color:var(--fg)}
.vrow .steps td{border:0;border-top:1px solid var(--line);padding:5px 8px;background:none}
.vrow .steps tr:first-child td{border-top:0}
.empty{color:var(--mute);padding:30px 0}
.ev{background:var(--card);border:1px solid var(--line);border-radius:10px;
  padding:12px 14px;margin-bottom:8px;display:flex;gap:14px;align-items:flex-start;
  flex-wrap:wrap}
.ev.old{opacity:.5}
.evm{flex:1 1 260px;min-width:0}
.evw{font-weight:600;overflow-wrap:anywhere}
.evt{color:var(--mute);font-size:12px;margin-top:3px;overflow-wrap:anywhere}
.evr{flex:0 0 auto;text-align:right;display:flex;flex-direction:column;
  align-items:flex-end;gap:5px}
.cd{font-variant-numeric:tabular-nums;font-size:13px;white-space:nowrap}
.cd b{font-weight:600}
.rec{background:var(--card);border:1px solid var(--line);border-radius:10px;
     padding:12px 12px 8px;margin-bottom:10px}
.recr{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-bottom:6px}
.rec select,.rec input{font:inherit;font-size:13px;padding:5px 7px;color:var(--ink);
     border:1px solid var(--line);border-radius:6px;background:var(--bg);max-width:100%}
.rec input.sm{width:4.5em}
.rec input.gr{flex:1 1 9em;min-width:7em}
.rec button.go{font:inherit;font-size:13px;padding:6px 14px;border:0;cursor:pointer;
     border-radius:6px;background:var(--accent);color:#fff}
.rec button.go:disabled{opacity:.5;cursor:default}
.recmsg{color:var(--mute);font-size:12px;min-height:1.2em}
.rec .unit{font-size:12.5px;color:var(--mute);white-space:nowrap}
.rec .unit input{margin:0 3px}
.recmsg.bad{color:var(--warn)}
.bar{position:relative;height:6px;border-radius:3px;background:var(--chip);
     margin:12px 0 7px}
.bar .fill{position:absolute;left:0;top:0;bottom:0;border-radius:3px;
     background:var(--accent);opacity:.6}
.bar i{position:absolute;top:-4px;width:2px;height:14px;background:var(--line)}
.bar i.hit{background:var(--accent)}
.bar i.now{width:3px;height:18px;top:-6px;background:var(--warn)}
.marks{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:11.5px;color:var(--mute)}
.marks span.was{opacity:.45}
.marks span.next{color:var(--ink);font-weight:600}
.vial{display:block}
.vialh{display:flex;flex-wrap:wrap;align-items:baseline;gap:8px}
.vialh .evw{flex:1 1 auto}
.vialh .cd{color:var(--mute)}
.log{width:100%;table-layout:fixed}
.log td{font-size:12.5px;padding:6px 8px;vertical-align:top;overflow-wrap:anywhere}
.log td.when{width:6.2em;overflow-wrap:normal}
.log td.kd{width:6.5em}
.log td.when{white-space:nowrap;color:var(--mute);font-variant-numeric:tabular-nums}
.log td.kd{white-space:nowrap}
</style>
</head>
<body>
<header><div class="wrap">
  <h1>系統と交配</h1>
  <span class="sub" id="count"></span>
  <nav>
    <button data-v="inv" class="on">系統</button>
    <button data-v="cross">交配</button>
    <button data-v="virgin">バージン</button>
    <button data-v="now">進行状況</button>
  </nav>
</div></header>

<main class="wrap">
  <div id="inv">
    <div class="tools">
      <input type="search" id="q" placeholder="遺伝型・部品・id・呼び名で絞る">
      <label class="cb"><input type="checkbox" id="onlywarn"> 警告のあるものだけ</label>
      <label class="cb"><input type="checkbox" id="onlyrec"> 組み換え体だけ</label>
      <label class="cb"><input type="checkbox" id="onlytodo"> まだ瓶が無いものだけ</label>
    </div>
    <div class="scroll"><table>
      <thead><tr>
        <th>id</th><th>呼び名</th><th>X</th><th>第2</th><th>第3</th><th></th>
      </tr></thead>
      <tbody id="invbody"></tbody>
    </table></div>
  </div>

  <div id="cross" hidden>
    <div class="tools" id="projs"></div>
    <div id="crossbody"></div>
  </div>

  <div id="virgin" hidden>
    <p class="sub" style="margin:0 0 16px">
      母に立つ系統を集めたもの。♀の合計は、その系統から採るバージンの数。
      D の数字が同じ段は同じ日に立てられる。行を押すと、何に使うかが出る。
      <button class="lnk" onclick="allVirgin(true)">全部開く</button>
      <button class="lnk" onclick="allVirgin(false)">全部畳む</button></p>
    <div id="pickbody"></div><div id="virginbody"></div></div>

  <div id="now" hidden>
    <p class="sub" style="margin:0 0 16px">
      いつ解剖に行くか、立てた瓶がいつごろ使えるか、どの系統を作っている途中か。
      日取りは目安なので、細かい進み具合は追わない。
      <span id="nowhow"></span></p>
    <div id="nowform"></div>
    <div class="tools" id="vtools" hidden>
      <input type="search" id="vq" placeholder="交配中の瓶を呼び名・段で絞る">
      <select id="vsort">
        <option value="next">つぎの用事が近い順</option>
        <option value="start">立てた日が新しい順</option>
      </select>
      <select id="vkind">
        <option value="">交配も系統作りも</option>
        <option value="cross">交配の瓶だけ</option>
        <option value="stock">系統作りだけ</option>
      </select>
      <label class="cb"><input type="checkbox" id="vflat"> 帯をたたむ</label>
    </div>
    <div id="nowbody"></div>
  </div>

</main>

<aside id="panel"><button class="x" onclick="shut()">×</button><div id="pbody"></div></aside>

<script>
const DATA = /*DATA*/;
const esc = s => (s??"").toString().replace(/[&<>"]/g, c =>
  ({"&":"&amp;","<":"&lt;",">":"&gt;","\"":"&quot;"}[c]));

/* 裸の番号は部位特異的でない挿入体の通し番号。ランディングサイトと区別して書く */
const posOf = p => p.pos || DATA.sites[p.site] || "";
const siteText = p => !p.site ? "" :
  (/^[0-9]+[A-Za-z]?$/.test(p.site)
    ? "ランダム挿入 " + p.site + (p.pos ? " " + p.pos : "（位置不明）")
    : p.site + (posOf(p) ? " " + posOf(p) : ""));

/* 一覧ではサイト名だけ。番地（2L 22C3 2.13 Mb）は詳細で出す */
const siteShort = p => !p.site ? "" :
  (/^[0-9]+[A-Za-z]?$/.test(p.site) ? "ランダム挿入 " + p.site : p.site);

function armCell(a, full){
  if(!a) return "";
  const t = full ? siteText : siteShort;
  const parts = a.parts.map(p =>
    `<span class="part">${esc(p.name)}${p.site ? ` <span class="site">${esc(t(p))}</span>` : ""}</span>`
  ).join("");
  return parts + (a.bal ? `<span class="part bal">/ ${esc(a.bal)}</span>` : "");
}

let sel = null;
function invRows(){
  const q = document.getElementById("q").value.trim().toLowerCase();
  const w = document.getElementById("onlywarn").checked;
  const r = document.getElementById("onlyrec").checked;
  const t = document.getElementById("onlytodo").checked;
  return DATA.inventory.filter(x => {
    if(w && !x.warn.length) return false;
    if(r && !x.recombinant) return false;
    if(t && x.stocked === "済") return false;
    if(!q) return true;
    return (x.id + " " + x.label + " " + x.admin_label + " " + x.genotype + " " +
            x.notes).toLowerCase().includes(q);
  });
}
function drawInv(){
  const rows = invRows();
  document.getElementById("invbody").innerHTML = rows.map(x => `
    <tr data-id="${x.id}" class="${sel===x.id?"sel":""}${
      x.stocked === "済" ? "" : " todo"}">
      <td class="id">${esc(x.id)}</td>
      <td><span class="lab">${esc(x.label || "")}</span>${
        x.admin_label ? `<div class="sub">${esc(x.admin_label)}</div>` : ""}</td>
      <td>${esc(x.X)}</td>
      <td>${armCell(x.arms["2"])}</td>
      <td>${armCell(x.arms["3"])}</td>
      <td>${x.stocked === "済" ? "" : `<span class="chip s${
        x.stocked === "作成中" ? "1" : "2"}">${esc(x.stocked)}</span> `}${
        x.recombinant ? `<span class="chip">組 ${esc(x.recombinant)}</span> ` : ""}${
        x.warn.length ? `<span class="chip w">警告</span>` : ""}</td>
    </tr>`).join("") || `<tr><td colspan="6" class="empty">該当なし</td></tr>`;
  document.querySelectorAll("#invbody tr[data-id]").forEach(tr =>
    tr.onclick = () => openInv(tr.dataset.id));
  count();
}

function openInv(id){
  const x = DATA.inventory.find(v => v.id === id);
  sel = id; drawInv();
  const arm = (k, label) => {
    const a = x.arms[k];
    if(!a || (!a.parts.length && !a.bal)) return "";
    return `<div class="armrow"><b>${label}</b><div>${armCell(a, true)}</div></div>`;
  };
  document.getElementById("pbody").innerHTML = `
    ${x.label ? `<div class="sub">${esc(x.id)}</div>` : ""}
    <h3 style="margin:2px 0 10px">${esc(x.label || x.id)}</h3>
    <div class="gt">${esc(x.genotype)}</div>
    <div class="k">染色体ごと</div>
    ${x.X ? `<div class="armrow"><b>X</b><div>${esc(x.X)}</div></div>` : ""}
    ${arm("2","第2")}${arm("3","第3")}${arm("4","第4")}
    ${x.unplaced ? `<div class="armrow"><b>不明</b><div>${esc(x.unplaced)}</div></div>` : ""}
    <div class="k">そのほか</div>
    <dl>
      ${x.recombinant ? `<dt>組み換え</dt><dd>${esc(x.recombinant)}</dd>` : ""}
      ${x.sources ? `<dt>由来</dt><dd>${esc(x.sources)}</dd>` : ""}
      ${x.made_by ? `<dt>作った人</dt><dd>${esc(x.made_by)}</dd>` : ""}
      ${x.admin_label ? `<dt>管理ラベル</dt><dd>${esc(x.admin_label)}</dd>` : ""}
    </dl>
    ${x.notes ? `<div class="k">メモ</div><div class="note">${esc(x.notes)}</div>` : ""}
    ${x.warn.length ? `<div class="k">直すべきこと</div>` +
      x.warn.map(w => `<div class="warn">! ${esc(w)}</div>`).join("") : ""}
    ${x.interp.length ? `<div class="k">名前の解釈</div>` +
      x.interp.map(i => `<div class="note">· ${esc(i)}</div>`).join("") : ""}
  `;
  document.getElementById("panel").classList.add("open");
}
function shut(){ document.getElementById("panel").classList.remove("open"); sel=null; drawInv(); }

/* 状態 → チップの色。準備可だけ緑、保留は素のまま、残りは注意色 */
const statusCls = s => s === "準備可" ? " ok" : (s === "保留" || !s ? "" : " w");
const statusChip = s => `<span class="chip${statusCls(s)}">${esc(s)}</span>`;
const kindChip = k =>
  `<span class="chip${k === "対照" ? " ok" : ""}">${esc(k)}</span>`;

/* 目標の遺伝型は「X; 第2; 第3」の順。3 つに割れたときだけ染色体の名前を付ける */
function goalLines(goal){
  const xs = (goal || "").split("; ");
  const names = xs.length === 3 ? ["X ", "2 ", "3 "] : xs.map(() => "");
  const nl = String.fromCharCode(10);  /* 改行で染色体を分けて出す */
  return xs.map((t, i) => `<span class="arm">${names[i]}</span>${esc(t)}`).join(nl);
}
const recombChip = n =>
  n === "0" ? `<span class="chip ok">組み換えなし</span>`
            : (n === "—" ? `<span class="chip w">—</span>`
                         : `<span class="chip w">組み換え ${esc(n)} 回</span>`);

const opened = new Set();   /* 開いている条件 */
const openedG = new Set();  /* 手順まで開いている最終遺伝型 */

/* id は内部のもの。表には 呼び名 → 管理ラベル → id の順で出す */
const nm = x => DATA.names[x] || x;

function stepsTable(g){
  if(!g.steps.length) return "";
  return `<div class="scroll"><table class="steps"><thead><tr><th></th><th>♀</th><th>♂</th>
    <th>できるもの</th></tr></thead><tbody>
    ${g.steps.map(t => `<tr><td>${esc(t.step)}</td><td class="pn">${
        t.swap ? "♀ " + esc(nm(t.mother)) + " または " + esc(nm(t.father))
               : "♀ " + esc(nm(t.mother))}</td>
      <td class="pn">${
        t.swap ? `<span class="either">♂ もう一方</span>`
               : "♂ " + esc(nm(t.father))}</td>
      <td><div class="gt2">${esc(t.result)}</div>${
        t.notes ? `<div class="note">${esc(t.notes)}</div>` : ""}</td>
      </tr>`).join("")}
    </tbody></table></div>`;
}

/* 2 段目: 読み出しごと、あるいは系統の組み方ごとの最終遺伝型 */
function gtBlock(g){
  const key = g.condition + "/" + g.variant;
  const on = openedG.has(key);
  return `<div class="gt1">
    <div class="gh"><span class="vn">${esc(g.variant)}</span>
      <span class="chip">♀ ${esc(nm(g.parent))} × ♂ ${esc(nm(g.effector))}</span>
      ${recombChip(g.recomb)}${statusChip(g.status)}</div>
    <div class="gt2">${goalLines(g.goal)}</div>
    ${g.notes ? `<div class="note">${esc(g.notes)}</div>` : ""}
    <button class="more" data-g="${esc(key)}">${
      on ? "手順を閉じる" : "交配の手順を見る（" + g.steps.length + " 段）"}</button>
    ${on ? stepsTable(g) : ""}</div>`;
}

/* 空白を除いて同じか。「MBON07→PPL106」と「MBON07 → PPL106」を同じものと見る */
const same = (a, b) => (a || "").replace(/\s/g, "") === (b || "").replace(/\s/g, "");

/* 1 段目: 条件 */
function condCard(c, byPair){
  const on = opened.has(c.id);
  /* 見出しは conditions.csv の呼び名。もとの長い名前と、条件ごとに違う pair は脇に回す */
  const title = DATA.labels[c.id] || c.name;
  const sub = [same(c.name, title) ? "" : c.name,
               (byPair && !same(c.pair, title)) ? c.pair : ""].filter(Boolean).join(" ・ ");
  /* 読み出しごとに状態を出す。片方だけ今日できる、が一覧で分かるように */
  const tags = c.gts.map(g => {
    const nm = (g.variant === g.readout ? g.readout : g.variant.split("（")[0]).trim();
    /* 名前が空なら状態だけ。空の札に先頭の空白を残さない */
    return `<span class="chip${statusCls(g.status)}">${
      nm ? esc(nm) + " " : ""}${esc(g.status)}</span>`;
  });
  return `<div class="cond${on ? " on" : ""}" data-c="${esc(c.id)}">
    <div class="ct">${on ? "▾ " : "▸ "}${esc(title)}${
      sub ? `<span class="kindsub">${esc(sub)}</span>` : ""}</div>
    <div class="cs">${kindChip(c.kind)}${tags.join("")}</div>
  </div>` + (on ? `<div class="gts">${c.gts.map(gtBlock).join("")}${
      c.notes ? `<div class="note">${esc(c.notes)}</div>` : ""}</div>` : "");
}

/* プロジェクトごとに見る。選んだものだけ出す */
const picked = new Set(DATA.projects);
function drawProjs(){
  document.getElementById("projs").innerHTML = DATA.projects.map(k => {
    const n = DATA.conditions.filter(c => c.project === k).length;
    return `<button class="proj${picked.has(k) ? " on" : ""}" data-p="${esc(k)}">${
      esc(k)}<span style="opacity:.6"> ${n}</span></button>`;
  }).join("");
  document.querySelectorAll(".proj").forEach(b => b.onclick = () => {
    picked.has(b.dataset.p) ? picked.delete(b.dataset.p) : picked.add(b.dataset.p);
    drawProjs(); drawCross(); count();
  });
}
function crossRows(){
  return DATA.conditions.filter(c => picked.has(c.project));
}
function drawCross(){
  const out = [];
  DATA.projects.filter(k => picked.has(k)).forEach(k => {
    const cs = DATA.conditions.filter(c => c.project === k);
    if(!cs.length) return;
    const byPair = new Set(cs.map(c => c.pair)).size > 1;
    out.push(`<div class="sec"><h2>${esc(k)}</h2>${
      byPair ? "" : `<span class="pair">${esc(cs[0].pair)}</span>`}</div>`);
    cs.forEach(c => out.push(condCard(c, byPair)));
  });
  document.getElementById("crossbody").innerHTML = out.join("") ||
    `<div class="empty">選んだプロジェクトの交配はまだありません</div>`;
  document.querySelectorAll(".cond").forEach(el => el.onclick = () => {
    opened.has(el.dataset.c) ? opened.delete(el.dataset.c) : opened.add(el.dataset.c);
    drawCross();
  });
  document.querySelectorAll(".more").forEach(b => b.onclick = ev => {
    ev.stopPropagation();
    openedG.has(b.dataset.g) ? openedG.delete(b.dataset.g) : openedG.add(b.dataset.g);
    drawCross();
  });
}

const VKIND = {stock: "系統の瓶から採る", bottle: "交配の瓶から採る（選りながら）",
               making: "まだ stock 化が済んでいない", none: "inventory にも無い"};
function drawPicks(){
  const open = document.getElementById("pickbody").classList.contains("open");
  const rows = DATA.picks.map(p => `<div class="prow">
      <div class="pmain"><div class="pw">${esc(p.step)} ・ ${esc(p.where)}</div>
        ${p.sides.map(x => `<div class="pill">${esc(x)}</div>`).join("")}${
        p.homo ? `<div class="homo">${esc(p.homo)}</div>` : ""}</div>
      <div class="pn3">♀ ${p.need}</div></div>`).join("");
  document.getElementById("pickbody").innerHTML = `
    <div class="sec"><h2>どちらから採ってもよい段
      <button class="lnk" onclick="togglePicks()">${open ? "畳む" : `${
        DATA.picks.length} 段を開く`}</button></h2></div>
    <p class="sub" style="margin:-6px 0 12px">♀♂ を入れ替えても同じ子ができる段。
      片方だけ採ればよい。下の一覧では両方に数が入っているので、決めた側だけ数える。</p>
    ${open ? `<div class="vrow open">${rows}</div>` : ""}`;
}

function togglePicks(){
  document.getElementById("pickbody").classList.toggle("open");
  drawPicks();
}

function drawVirgin(){
  drawPicks();
  const out = [];
  let kind = null;
  DATA.virgins.forEach(v => {
    if(v.kind !== kind){ kind = v.kind;
      out.push(`<div class="sec"><h2>${esc(VKIND[kind])}</h2></div>`); }
    out.push(`<div class="vrow"><div class="vhead" role="button" tabindex="0">
      <span class="caret"></span>
      <span class="ct">♀ <span class="${v.sub ? "gt2 inl" : ""}">${esc(v.name)}</span>${
        v.sub ? `<span class="kindsub">${esc(v.sub)}</span>` : ""}</span>
      ${v.need ? `<span class="chip${v.kind === "stock" ? "" : " w"}">♀ ${v.need}</span>` : ""}
      ${v.opt ? `<span class="chip o">選 ♀ ${v.opt}</span>` : ""}
      <span class="chip">${v.steps.length} 段</span></div>
      <table class="steps"><tbody>${v.steps.map(t => `<tr>
        <td>${esc(t.step)}</td>
        <td>${esc(t.where)}${t.homo ? `<div class="homo">${esc(t.homo)}</div>` : ""}${
          t.instead ? `<div class="either">${
            esc(t.instead)} から採ってもよい</div>` : ""}</td>
        <td class="vn2${t.instead ? " opt" : ""}">♀ ${t.need}</td>
      </tr>`).join("")}</tbody></table></div>`);
  });
  const body = document.getElementById("virginbody");
  body.innerHTML = out.join("");
  body.onclick = e => {
    const h = e.target.closest(".vhead");
    if(h) h.parentNode.classList.toggle("open");
  };
  body.onkeydown = e => {
    if(e.key !== "Enter" && e.key !== " ") return;
    const h = e.target.closest(".vhead");
    if(h){ e.preventDefault(); h.parentNode.classList.toggle("open"); }
  };
}

/* ───── 進行状況 ───── */
/* 同じ index.html を 2 通りの開き方で使う。二重起動の話ではなく、開き方の話。
   ・ そのまま開く（file:）  … 読むだけ。通信しないので書く口は出さない
   ・ python serve.py 越し（http:）… 記録のフォームと ✓ が出る */
const CAN_WRITE = location.protocol === "http:";
let DS = [], VS = [], MK = [], ALLV = [];
/* 交配中の瓶の見せ方。打った文字が消えないよう、道具立ては #nowbody の外に置く */
const VOPT = {q: "", sort: "next", kind: "", flat: false, day: ""};

/* 書くのはこの 2 つだけ。閉じるのは ✓（種類は「済」） */
const KINDS = [["交配", "交配の瓶を立てた"], ["white pupa", "white pupa（0h APF）"]];
/* 条件の選び口で「呼び名を打つ」を表す値。条件の id にも INV の id にも無い形 */
const FREE = "*";

/* 「どこの / どの段」。段は空のことがあるので、空なら区切りごと落とす */
const slash = (a, b) => b ? `${a} / ${b}` : a;

const CRLF = String.fromCharCode(13, 10);
const toDate = s => new Date(s.replace(" ", "T"));
const pad = n => String(n).padStart(2, "0");
const stamp = d => `${d.getFullYear()}${pad(d.getMonth() + 1)}${pad(d.getDate())}T${
  pad(d.getHours())}${pad(d.getMinutes())}00`;
/* DTSTAMP だけは UTC。予定そのものは時刻帯を書かず、読み込んだ側の時刻帯で入れる */
const utcStamp = d => d.toISOString().replace(/[-:]/g, "").slice(0, 15) + "Z";

/* 締切は壁時計で出す。残り時間は数えない（22 時間の仕事に秒針は要らないし、
   記録は後から書くものなので、開いた瞬間に赤くなっても意味を持たない）。
   今日・明日だけ名前で呼び、過ぎたものは薄くして下に送る。開いた時に 1 回決める */
const WD = ["日", "月", "火", "水", "木", "金", "土"];
const ymd = d => `${d.getFullYear()}-${pad(d.getMonth() + 1)}-${pad(d.getDate())}`;
const md = s => `${+s.slice(5, 7)}/${+s.slice(8, 10)}`;
function dayName(s){
  const t = new Date(), m = new Date(); m.setDate(m.getDate() + 1);
  const day = s.slice(0, 10);
  if(day === ymd(t)) return "今日";
  if(day === ymd(m)) return "明日";
  return `${md(s)}（${WD[toDate(s).getDay()]}）`;
}
const past = s => toDate(s) < new Date();
/* 日付だけで数える。瓶の話に時刻は要らない */
const dayNo = s => Math.floor((new Date(ymd(new Date())) - new Date(s)) / 86400000);

/* つぎの用事まであと何日か。目安を使い切った瓶は後ろへ */
const nextIn = v => { const d = dayNo(v.start);
  const m = v.marks.find(x => x.day > d); return m ? m.day - d : 999; };

function vialList(){
  const q = VOPT.q.trim().toLowerCase();
  let xs = ALLV.filter(v => !VOPT.kind
    || (VOPT.kind === "stock") === (v.about === "系統"));
  if(q) xs = xs.filter(v =>
    `${v.where} ${v.step} ${v.note || ""}`.toLowerCase().includes(q));
  if(VOPT.day) xs = xs.filter(v => v.marks.some(m => m.at === VOPT.day));
  return xs.sort(VOPT.sort === "next"
    ? (a, b) => nextIn(a) - nextIn(b) || (a.start < b.start ? 1 : -1)
    : (a, b) => a.start < b.start ? 1 : -1);
}

/* これから 7 日の用事を日ごとに数える。瓶が何十本もあると、
   帯を上から読んでいられないため。日付を押すとその日の瓶だけ残る */
function agenda(){
  const t0 = new Date(ymd(new Date())), by = {};
  ALLV.forEach(v => v.marks.forEach(m => {
    const n = Math.round((new Date(m.at) - t0) / 86400000);
    if(n < 0 || n > 6) return;
    const e = by[m.at] = by[m.at] || {};
    e[m.name] = (e[m.name] || 0) + 1;
  }));
  return Object.keys(by).sort().map(at => [at, by[at]]);
}

/* まとめて書いた本数。記録のあと頁を取り直すので、住所に載せて持ち越す */
const UNDO_N = Math.max(1, +new URLSearchParams(location.search).get("u") || 1);

async function send(body, path, wrote){
  const m = document.getElementById("f_msg"), go = document.getElementById("f_go");
  if(m){ m.textContent = "書いています…"; m.className = "recmsg"; }
  if(go) go.disabled = true;
  try{
    const r = await fetch(path || "/api/log", {method: "POST",
      headers: {"Content-Type": "application/json", "X-Genotypes": "1"},
      body: JSON.stringify(body)});
    const j = await r.json();
    if(!j.ok) throw new Error(j.error || "書けなかった");
    /* 作り直したものを読み直す。溜め込まれた古い頁が出ないよう、別の住所にして取り直す */
    location.replace(location.pathname + "?r=" + Date.now()
      + (wrote > 1 ? "&u=" + wrote : "") + "#now");
  }catch(e){
    if(go) go.disabled = false;
    if(m){ m.textContent = "× " + e.message; m.className = "recmsg bad"; }
    else alert("書けなかった: " + e.message);
  }
}
/* ✓。閉じたい記録の at を target に書くだけ。押した時刻は残さない */
const shutRow = (x, at) => ({kind: "済", condition: x.condition,
                             variant: x.variant, step: x.step, target: at});
const shutRec = (x, at) => send(shutRow(x, at), null, 1);
function undoLast(n){
  const k = Math.max(1, n || 1);
  if(confirm(k > 1 ? `直前の記録を ${k} 件まとめて取り消します。よろしいですか？`
                   : "直前の記録を 1 件取り消します。よろしいですか？"))
    send({n: k}, "/api/undo");
}

/* 打たずに選ぶ。INV は steps.csv の母から引くので、どこにも出てこない */
function drawForm(){
  const how = document.getElementById("nowhow");
  if(!CAN_WRITE){
    how.innerHTML = "記録するなら <code>python serve.py</code>。";
    return;
  }
  how.textContent = "";
  const cs = DATA.conditions.filter(c => c.gts.some(g => g.steps.length));
  /* まだ瓶が無い系統も選べる。交配の計画に無い、ストック化や組み換えの瓶のため */
  const sk = DATA.inventory.filter(r => (r.stocked || "済").trim() !== "済");
  /* すでにある呼び名。打ち直さずに済むよう、候補として出す */
  const seen = [...new Set(DATA.now.vials.filter(v => v.about === "呼び名")
                                         .map(v => v.title))].sort();
  document.getElementById("nowform").innerHTML = `<div class="rec">
    <div class="recr">
      <select id="f_kind">${KINDS.map(k =>
        `<option value="${esc(k[0])}">${esc(k[1])}</option>`).join("")}</select>
      <select id="f_cond">
        <optgroup label="交配の段">${cs.map(c =>
          `<option value="${esc(c.id)}">${esc(DATA.labels[c.id] || c.id)}</option>`
          ).join("")}</optgroup>${
        sk.length ? `<optgroup label="系統を作る">${sk.map(r =>
          `<option value="${esc(r.id)}">${esc(r.label || r.id)}</option>`
          ).join("")}</optgroup>` : ""}
        <optgroup label="そのほか">
          <option value="${FREE}">呼び名を打つ…</option></optgroup></select>
      <select id="f_var"></select><select id="f_step"></select>
      <input id="f_name" class="gr" list="f_names" placeholder="瓶の呼び名" hidden>
      <datalist id="f_names">${seen.map(x =>
        `<option value="${esc(x)}">`).join("")}</datalist>
      <input id="f_sfree" class="gr" placeholder="段（任意。例 17 行目）" hidden>
    </div>
    <div class="recr">
      <input type="date" id="f_date"><input type="time" id="f_time">
      <span class="unit" id="f_apfl">解剖まで
        <input id="f_apf" class="sm" value="${DATA.now.apf}">h</span>
      <select id="f_temp"><option value="25">25℃</option>
        <option value="18">18℃</option></select>
      <input id="f_n" class="sm" placeholder="数">
      <input id="f_note" class="gr" placeholder="ひとこと">
      <button class="go" id="f_go">記録する</button>
    </div>
    <div class="recmsg" id="f_msg"></div></div>`;

  const g = id => document.getElementById(id);
  const fill = (s, xs) => s.innerHTML = xs.map(x =>
    `<option value="${esc(x)}">${esc(x)}</option>`).join("");
  const cond = () => DATA.conditions.find(c => c.id === g("f_cond").value);
  const free = () => g("f_cond").value === FREE;
  const onVar = () => fill(g("f_step"), cond()
    ? (cond().gts.find(x => x.variant === g("f_var").value)?.steps || []).map(t => t.step)
    : DATA.stockSteps);
  /* 最終遺伝型の名前は空のことがある。値は空のまま送り、見た目だけ読み出しで補う */
  /* 系統を作る瓶に最終遺伝型は無い。値は空のまま送り、選べないようにしておく。
     呼び名を打つときは、選ぶ口を伏せて打つ口に替える */
  const onCond = () => {
    const f = free();
    ["f_var", "f_step"].forEach(id => g(id).hidden = f);
    ["f_name", "f_sfree"].forEach(id => g(id).hidden = !f);
    if(f){ g("f_name").focus(); return; }
    const c = cond();
    g("f_var").innerHTML = c
      ? c.gts.filter(x => x.steps.length).map(x => `<option value="${esc(x.variant)}">${
          esc(x.variant || x.readout || "（名前なし）")}</option>`).join("")
      : `<option value="">（系統作り）</option>`;
    g("f_var").disabled = !c;
    onVar();
  };
  /* 時刻が要るのは white pupa だけ。温度が要るのは交配だけ */
  function onKind(){
    const wp = g("f_kind").value === "white pupa";
    g("f_time").hidden = !wp;
    g("f_apfl").hidden = !wp;
    g("f_temp").hidden = wp;
    g("f_n").placeholder = wp ? "匹" : "本";
  }
  g("f_cond").onchange = onCond; g("f_var").onchange = onVar;
  g("f_kind").onchange = onKind;
  const t = new Date();
  g("f_date").value = ymd(t);
  g("f_time").value = `${pad(t.getHours())}:${pad(t.getMinutes())}`;
  onCond(); onKind();
  g("f_go").onclick = () => {
    const f = free(), nm = g("f_name").value.trim();
    if(f && !nm){
      const m = g("f_msg");
      m.textContent = "× 呼び名を書いてください"; m.className = "recmsg bad";
      g("f_name").focus(); return;
    }
    send({
    kind: g("f_kind").value,
    condition: f ? "" : g("f_cond").value,
    variant: f ? nm : g("f_var").value,
    step: f ? g("f_sfree").value.trim() : g("f_step").value, date: g("f_date").value,
    time: g("f_time").hidden ? "" : g("f_time").value,
    apf: g("f_apfl").hidden ? "" : g("f_apf").value.trim(),
    temp: g("f_temp").hidden ? "" : g("f_temp").value,
    n: g("f_n").value.trim(), note: g("f_note").value.trim()});
  };
}

/* ics は Google カレンダーが読める素のテキスト。時刻帯を書かない「浮いた時刻」で出すので、
   読み込んだカレンダー側の時刻帯で入る。UID を固定してあるので、入れ直すと上書きになる */
const icsText = s => (s ?? "").toString()
  .replace(/\\/g, "\\\\").replace(/[;,]/g, c => "\\" + c);
/* 中身の改行は「\n」の 2 文字で書く。生の改行を入れると、そこで行が切れて壊れる */
const icsBody = (...xs) => xs.filter(Boolean).map(icsText).join("\\n");
/* UID。日本語は \w で全部落ちるので、落とした形だけでは別の瓶どうしが重なる。
   元の字面から作った番号を足して分ける。同じものなら何度でも同じ値になるので、
   入れ直せば増えずに上書きになる */
function uidOf(s){
  let h = 5381;
  for(let i = 0; i < s.length; i++) h = ((h * 33) ^ s.charCodeAt(i)) >>> 0;
  return s.replace(/[^\w-]/g, "") + "-" + h.toString(36);
}
function icsEvent(d){
  const st = toDate(d.due), en = new Date(st.getTime() + 60 * 60000);
  const uid = uidOf(d.condition + "-" + d.step + "-" + d.picked);
  return ["BEGIN:VEVENT", "UID:" + uid + "@genotypes",
    "DTSTAMP:" + utcStamp(new Date()),
    "DTSTART:" + stamp(st), "DTEND:" + stamp(en),
    /* 件名は短く。カレンダーの升目に収まらないと何の予定か読めない */
    "SUMMARY:" + icsText(`解剖 ${d.apf}h ・ ${slash(d.title, d.step)}`),
    "DESCRIPTION:" + icsBody(slash(d.where, d.step),
      `white pupa ${d.picked}${d.n ? " ・ " + d.n + " 匹" : ""}`, d.note),
    "BEGIN:VALARM", "TRIGGER:-PT30M", "ACTION:DISPLAY",
    "DESCRIPTION:" + icsText("解剖 30 分前"), "END:VALARM", "END:VEVENT"].join(CRLF);
}
function icsFile(events){
  return ["BEGIN:VCALENDAR", "VERSION:2.0", "PRODID:-//genotypes//JP",
          "CALSCALE:GREGORIAN", ...events, "END:VCALENDAR"].join(CRLF) + CRLF;
}
function saveIcs(events, name){
  if(!events.length) return;
  const a = document.createElement("a");
  a.href = "data:text/calendar;charset=utf-8," + encodeURIComponent(icsFile(events));
  a.download = name;
  a.click();
}
function saveDissect(i){
  const ds = i < 0 ? DS : [DS[i]];
  saveIcs(ds.map(icsEvent), i < 0 ? "dissection.ics"
    : `dissection-${ds[0].step}-${ds[0].due.slice(0, 10)}.ics`);
}

/* 瓶から「採りに行く期間」。WINDOWS に書いた目安を丸一日の予定で出す。
   DTEND は入らない日を指すので、2 日間なら開始日 +2 日を書く */
const dayStr = s => s.replace(/-/g, "");
function vialEvents(v){
  return v.marks.filter(m => m.win > 0).map(m => {
    const en = new Date(m.at + "T00:00:00");
    en.setDate(en.getDate() + m.win);
    const uid = uidOf(v.condition + "-" + v.step + "-" + v.start + "-d" + m.day);
    return ["BEGIN:VEVENT", "UID:" + uid + "@genotypes",
      "DTSTAMP:" + utcStamp(new Date()),
      "DTSTART;VALUE=DATE:" + dayStr(m.at), "DTEND;VALUE=DATE:" + dayStr(ymd(en)),
      "SUMMARY:" + icsText(`${m.name} ・ ${slash(v.title, v.step)}`),
      "DESCRIPTION:" + icsBody(slash(v.where, v.step),
        `${v.start} に立てた瓶（${v.temp}℃${v.n ? "・" + v.n + " 本" : ""}）の ${
          m.day} 日目から ${m.win} 日間`, v.note),
      "BEGIN:VALARM", "TRIGGER;RELATED=START:PT9H", "ACTION:DISPLAY",
      "DESCRIPTION:" + icsText(m.name), "END:VALARM", "END:VEVENT"].join(CRLF);
  });
}
function saveVial(i){
  const vs = i < 0 ? VS : [VS[i]];
  saveIcs(vs.flatMap(vialEvents),
    i < 0 ? "vials.ics" : `vial-${vs[0].step}-${vs[0].start}.ics`);
}

/* 瓶 1 本。立てた日からの目取りを帯にする */
function vialCard(v, i){
  const d = dayNo(v.start), span = v.marks[v.marks.length - 1].day || 1;
  const next = v.marks.find(m => m.day > d);
  const cur = [...v.marks].reverse().find(m => m.day <= d);
  const at = Math.max(0, Math.min(100, d / span * 100));
  return `<div class="ev vial${VOPT.flat ? " flat" : ""}">
    <div class="vialh"><div class="evw">${esc(slash(v.where, v.step))}</div>
      <div class="cd">${esc(md(v.start))} 立てた ・ ${d} 日目${
        v.temp === "18" ? " ・ 18℃" : ""}${v.n ? ` ・ ${esc(v.n)} 本` : ""}</div>
      <button class="lnk" onclick="saveVial(${i})">ics</button>${
      CAN_WRITE ? `<button class="lnk" onclick="flipVial(${i})">フリップ ⟳</button>
        <button class="lnk" onclick="shutVial(${i})">片付けた ✓</button>` : ""}
    </div>
    ${v.note ? `<div class="evt">${esc(v.note)}</div>` : ""}
    <div class="bar"><div class="fill" style="width:${at}%"></div>${
      v.marks.map(m => `<i class="${m.day <= d ? "hit" : ""}" style="left:${
        m.day / span * 100}%"></i>`).join("")}<i class="now" style="left:${at}%"></i></div>
    <div class="marks">${v.marks.map(m => `<span class="${
      m.day <= d ? "was" : (m === next ? "next" : "")}">${esc(m.name)} ${
      esc(md(m.at))}${m.win > 1 ? `〜${esc(m.win)}日` : ""}</span>`).join("")}</div>
    <div class="evt">${cur ? `いまは「${esc(cur.name)}」を過ぎたころ` : "まだ産卵中"}${
      next ? ` ・ つぎは ${esc(next.name)}（${
        next.day - d === 0 ? "今日" : `あと ${next.day - d} 日`}）` : " ・ 目安は終わり"}</div>
  </div>`;
}
/* ───── フリップ ─────
   親を新しい瓶へ移すこと。系統も掛け合わせもそのままで、立てた日だけ今日になる。
   瓶が 1 本増えるだけ。元の瓶はそのまま残る。親が居なくなっても、
   中の子はこれから羽化してくるため */
const flipRow = v => ({kind: "交配", condition: v.condition, variant: v.variant,
                       step: v.step, date: ymd(new Date()), temp: v.temp, n: v.n});

function flipVial(i){
  const v = VS[i];
  if(confirm(`${slash(v.where, v.step)}（${md(v.start)} 立てた）を、`
      + `今日 ${md(ymd(new Date()))} に立てた瓶として増やします。`))
    send(flipRow(v), null, 1);
}

/* 出ている瓶をまとめてフリップ。呼び名や日付で絞ってから押す */
function flipShown(){
  if(!VS.length) return;
  const LF = String.fromCharCode(10),
        names = VS.slice(0, 5).map(v => "・ " + slash(v.where, v.step)).join(LF);
  if(confirm(`いま出ている ${VS.length} 本を、`
      + `今日 ${md(ymd(new Date()))} に立てた瓶として増やします。`
      + LF + LF + names
      + (VS.length > 5 ? LF + `ほか ${VS.length - 5} 本` : "")
      + LF + LF + "よろしいですか？"))
    send({rows: VS.map(flipRow)}, null, VS.length);
}

function shutVial(i){
  const v = VS[i];
  if(confirm(`${slash(v.where, v.step)}（${md(v.start)} 立てた）を一覧から外します。`))
    shutRec(v, v.key);
}

/* いま出ている瓶をまとめて片付ける。絞り込んだ分だけに効くので、
   呼び名や日付で絞ってから押す。書き直しは 1 回で、取り消しもまとめてできる */
function shutShown(){
  if(!VS.length) return;
  const names = VS.slice(0, 5).map(v => "・ " + slash(v.where, v.step))
                  .join(String.fromCharCode(10));
  if(!confirm(`いま出ている ${VS.length} 本を一覧から外します。`
      + String.fromCharCode(10, 10) + names
      + (VS.length > 5 ? String.fromCharCode(10) + `ほか ${VS.length - 5} 本` : "")
      + String.fromCharCode(10, 10) + "よろしいですか？")) return;
  send({rows: VS.map(v => shutRow(v, v.key))}, null, VS.length);
}

/* ───── 瓶の記録が無い系統 ─────
   まだ瓶が無い（stocked が「済」でない）のに、立てた瓶の記録も無いもの。
   日付が分からないので上の帯には出せない。記録を書けばここから消えて瓶になる。
   stocked の空欄は「済」と読む。バージン取りの側と揃えてある */
function making(){
  const st = {}, nm = {};
  DATA.inventory.forEach(r => {
    st[r.id] = (r.stocked || "済").trim();
    nm[r.id] = r.label || r.admin_label || r.id;
  });
  /* 誰を待っているか。同じ条件の別の最終遺伝型が同じ段を持つので、重なりは畳む */
  const wait = {};
  DATA.conditions.forEach(c => c.gts.forEach(g => g.steps.forEach(t => {
    [t.mother, t.father].forEach(who => {
      if(!who || st[who] === undefined || st[who] === "済") return;
      const k = `${DATA.labels[c.id] || c.id} / ${t.step}`;
      const xs = wait[who] = wait[who] || [];
      if(!xs.includes(k)) xs.push(k);
    });
  })));
  /* すでに瓶の記録があるものは、上の「交配中の瓶」に日付付きで出ている */
  const hasVial = new Set(DATA.now.vials.map(v => v.condition));
  /* 作成中が先。同じ状態なら、止めている段の多い順 */
  const rank = x => x === "作成中" ? 0 : 1;
  return DATA.inventory.filter(r => st[r.id] !== "済" && !hasVial.has(r.id))
    .map(r => ({id: r.id, name: nm[r.id], state: st[r.id], wait: wait[r.id] || []}))
    .sort((a, b) => rank(a.state) - rank(b.state)
                 || b.wait.length - a.wait.length
                 || (a.id < b.id ? -1 : 1));
}

function drawNow(){
  const n = DATA.now, out = [];
  /* 目安が終わって 2 週間たった瓶は、押さなくても落ちる。
     近いうちの用事もこれを数えるので、何より先に組み立てる */
  ALLV = n.vials.filter(v => !past(v.gone + " 00:00"));
  if(n.warn.length)
    out.push(`<div class="sec"><h2>記録の直すべきこと</h2></div>` +
      n.warn.map(w => `<div class="warn">! ${esc(w)}</div>`).join(""));

  const ag = agenda();
  if(ag.length)
    out.push(`<div class="sec"><h2>近いうちの用事</h2>
      <span class="pair">これから 7 日</span></div>
      <table class="log"><tbody>${ag.map(([at, e]) =>
        `<tr class="${VOPT.day === at ? "sel" : ""}" onclick="vset('day','${at}')"
           ><td class="when">${esc(dayName(at))}</td><td>${
          Object.keys(e).map(k => `<span class="chip">${esc(k)} ${e[k]}</span>`)
            .join(" ")}</td></tr>`).join("")}</tbody></table>`);

  /* 過ぎたものを下に。同じ側では締切の早い順 */
  DS = n.dissect.slice().sort((a, b) =>
    (past(a.due) - past(b.due)) || (a.due < b.due ? -1 : 1));
  out.push(`<div class="sec"><h2>解剖の予定</h2>${
    DS.length > 1 ? `<button class="lnk" onclick="saveDissect(-1)">${
      DS.length} 件まとめて ics</button>` : ""}</div>`);
  out.push(DS.length ? DS.map((d, i) => `<div class="ev${past(d.due) ? " old" : ""}">
      <div class="evm"><div class="evw">${esc(slash(d.where, d.step))}</div>
        <div class="evt">white pupa ${esc(d.picked)} の ${esc(d.apf)}h 後${
          d.n ? ` ・ ${esc(d.n)} 匹` : ""}${d.note ? ` ・ ${esc(d.note)}` : ""}</div></div>
      <div class="evr"><div class="cd"><b>${esc(dayName(d.due))}</b> ${
        esc(d.due.slice(11))}</div>
        <button class="lnk" onclick="saveDissect(${i})">ics</button>${
        CAN_WRITE ? `<button class="lnk ok" onclick="shutRec(DS[${i}], DS[${i}].picked)"
          >解剖した ✓</button>` : ""}</div>
    </div>`).join("")
    : `<div class="empty">white pupa の記録がない</div>`);

  VS = vialList();
  document.getElementById("vtools").hidden = !ALLV.length;
  out.push(`<div class="sec"><h2>交配中の瓶</h2>${
    VS.length > 1 ? `<button class="lnk" onclick="saveVial(-1)">${
      VS.length} 本まとめて ics</button>` : ""}${
    CAN_WRITE && VS.length > 1
      ? `<button class="lnk" onclick="flipShown()">${
          VS.length} 本まとめてフリップ ⟳</button>
         <button class="lnk" onclick="shutShown()">${
          VS.length} 本まとめて片付けた ✓</button>` : ""}<span class="pair">${
    VS.length < ALLV.length ? `${VS.length} / ${ALLV.length} 本` : `${ALLV.length} 本`}${
    n.vials.length > ALLV.length ? ` ・ 古いもの ${
      n.vials.length - ALLV.length} 本は省いた` : ""}</span>${
    VOPT.day ? `<button class="lnk" onclick="vset('day','')">${
      esc(md(VOPT.day))} の用事がある瓶だけ ×</button>` : ""}</div>`);
  out.push(VS.length ? VS.map(vialCard).join("")
    : `<div class="empty">${ALLV.length
        ? "絞り込みに当てはまる瓶が無い" : "立てている瓶の記録がない"}</div>`);

  MK = making();
  const blk = MK.filter(m => m.wait.length).length;
  out.push(`<div class="sec"><h2>瓶の記録が無い系統</h2>${
    MK.length ? `<span class="pair">${MK.length} 系統${
      blk ? ` ・ うち ${blk} 系統が交配を止めている` : ""}</span>` : ""}</div>`);
  out.push(MK.length ? MK.map(m => `<div class="ev">
      <div class="evm"><div class="evw">${esc(m.name)}
        <span class="pair">${esc(m.id)}</span></div>${
        m.wait.length
          ? `<div class="evt">待っている段 ・ ${m.wait.map(esc).join(" ／ ")}</div>`
          : `<div class="evt">いまのところ、どの段も待っていない</div>`}</div>
      <div class="evr"><span class="chip${statusCls(m.state)}">${esc(m.state)}</span></div>
    </div>`).join("")
    : `<div class="empty">作っている途中の系統は、どれも瓶の記録がある</div>`);

  if(n.recent.length)
    out.push(`<div class="sec"><h2>記録（新しい順）</h2>
      <span class="pair">${n.total} 件</span>${
      CAN_WRITE ? `<button class="lnk" onclick="undoLast(${UNDO_N})">直前の ${
        UNDO_N} 件を取り消す</button>` : ""}</div>
      <table class="log"><tbody>${n.recent.map(r =>
        `<tr><td class="when">${esc(r.at.slice(0, 10))}<div>${
          esc(r.at.slice(11))}</div></td><td class="kd"><span class="chip">${
          esc(r.kind)}</span></td><td>${esc(r.where)}${
          r.step ? ` / ${esc(r.step)}` : ""}${
          r.n ? ` ・ ${esc(r.n)}` : ""}${
          r.note ? `<div class="evt">${esc(r.note)}</div>` : ""}</td></tr>`
      ).join("")}</tbody></table>`);
  document.getElementById("nowbody").innerHTML = out.join("");
}

function allVirgin(open){
  document.querySelectorAll("#virginbody .vrow")
          .forEach(r => r.classList.toggle("open", open));
}

function count(){
  const at = v => !document.getElementById(v).hidden;
  document.getElementById("count").textContent = at("virgin")
    ? `必ず ${DATA.virgins.filter(x => x.need).length} 種 ／ 選べる ${
        DATA.virgins.filter(x => !x.need && x.opt).length} 種`
    : at("now") ? `解剖待ち ${DS.length} 件 ／ 交配中 ${VS.length} 本 ／ 瓶が無い ${
        MK.length} 系統`
    : at("inv") ? `${invRows().length} / ${DATA.inventory.length} 系統`
                : `条件 ${crossRows().length} 件`;
}
document.querySelectorAll("nav button").forEach(b => b.onclick = () => {
  document.querySelectorAll("nav button").forEach(x => x.classList.toggle("on", x === b));
  ["inv", "cross", "virgin", "now"].forEach(k =>
    document.getElementById(k).hidden = k !== b.dataset.v);
  count(); shut();
});
["q","onlywarn","onlyrec","onlytodo"].forEach(id =>
  document.getElementById(id).addEventListener("input", drawInv));
/* 瓶の見せ方。日付はもう一度押すと外れる。
   onclick から呼ぶので、const ではなく関数宣言にしてある */
function vset(k, v){
  VOPT[k] = (k === "day" && VOPT.day === v) ? "" : v;
  drawNow(); count();
}
document.getElementById("vq").addEventListener("input", e => vset("q", e.target.value));
document.getElementById("vsort").onchange = e => vset("sort", e.target.value);
document.getElementById("vkind").onchange = e => vset("kind", e.target.value);
document.getElementById("vflat").onchange = e => vset("flat", e.target.checked);
document.addEventListener("keydown", e => { if(e.key === "Escape") shut(); });
drawInv(); drawProjs(); drawCross(); drawVirgin(); drawForm(); drawNow();
/* 記録したあとは作り直して読み直すので、開いていたタブに戻す */
if(location.hash === "#now") document.querySelector('nav button[data-v="now"]').click();
</script>
</body>
</html>
"""


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--open", action="store_true", help="作ってからブラウザで開く")
    args = ap.parse_args()
    out = build()
    if args.open:
        webbrowser.open(out.as_uri())


if __name__ == "__main__":
    main()
