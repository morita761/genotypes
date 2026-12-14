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
from pathlib import Path

import check as ck

HERE = Path(__file__).resolve().parent
OUT = HERE / "site" / "index.html"
CROSSES = HERE / "crosses"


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


def virgins(conds, names, stocked):
    """母に立つものを集める。系統の瓶・交配の瓶・まだ無いもの の 3 つに分ける。"""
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
    for c in conds:
        for g in c["gts"]:
            if g["status"] in ("保留", "組めない"):
                continue
            v = g["variant"].split("（")[0]
            # name はプロジェクト内で重なることがある（Connectomics は pair が本体）
            title = c["pair"] or c["name"]
            for t in g["steps"]:
                need = int(t["need_f"] or NEED_F)
                homo = homo_note(t, c["id"], g["variant"])
                # 入れ替え可なら、母にも父にもバージンが立ちうる
                sides = [t["mother"], t["father"]] if t["swap"] else [t["mother"]]
                if t["swap"]:
                    picks.append({"where": f'{c["name"]}・{v}', "step": t["step"],
                                  "need": need, "homo": homo,
                                  "sides": [names.get(x, x) for x in sides]})
                for i, who in enumerate(sides):
                    st = stocked.get(who, "")
                    kind = ("stock" if st == "済" else
                            "making" if st else
                            "bottle" if who.endswith("の子") else "none")
                    # 交配の瓶は条件ごとに別物。系統名のものは条件をまたいで同じもの
                    key = f'{title}・{v} の {who}' if kind == "bottle" else who
                    if kind == "bottle":
                        name = made.get((c["id"], g["variant"], who[:-3].strip()), who)
                        sub = key
                    else:
                        name, sub = names.get(who, who), ""
                    e = out.setdefault(key, {"name": name, "sub": sub, "kind": kind,
                                             "need": 0, "opt": 0, "steps": []})
                    e["opt" if t["swap"] else "need"] += need
                    other = sides[1 - i] if t["swap"] else ""
                    e["steps"].append({"where": f'{c["name"]}・{v}',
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
    vrows, vpicks = virgins(cr, names, stocked)
    data = {"inventory": inventory(), "conditions": cr, "sites": site_positions(),
            "projects": projects, "names": names,
            "virgins": vrows, "picks": vpicks}
    html = TEMPLATE.replace("/*DATA*/", json.dumps(data, ensure_ascii=False))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(html, encoding="utf-8")
    inv = data["inventory"]
    bad = sum(len(r["warn"]) for r in inv)
    by = "、".join(f"{k} {sum(1 for p in cr if p.get('project') == k)}"
                  for k in projects)
    print(f"{len(inv)} 系統 / 交配 {len(cr)} 件（{by}）/ 警告 {bad} 件 -> {OUT}")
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
tr.alt td.id{padding-left:26px}
tr.alt td{background:#fcfbf9}
.gt2{font-family:ui-monospace,"SFMono-Regular",Consolas,monospace;font-size:12px;
  line-height:1.6;white-space:pre-wrap;overflow-wrap:anywhere;min-width:360px}
.arm{color:var(--mute);font-family:inherit}
tr.det>td{background:#fbf9f5;padding:16px 20px}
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
.open-mark{color:var(--mute);font-size:11px}
.cards{display:grid;gap:16px}
.card{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:18px 20px}
.card h3{margin:0 0 4px;font-size:16px}
.card.alt{margin-left:26px;border-style:dashed;background:#fcfbf9}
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
.vhead.pk{cursor:default}
.pk2 .pill{display:inline-block;border:1px solid var(--line);border-radius:6px;
  padding:1px 8px;font-weight:600}
.pk2 .or{color:var(--mute);font-size:12px;margin:0 7px}
.steps.pk td{vertical-align:top}
.steps.pk .pw{color:var(--mute);font-size:12px;margin-bottom:4px}
.steps.pk .pill{display:block;border:0;border-radius:0;padding:1px 0 1px 15px;
  overflow-wrap:anywhere;
  position:relative;font-weight:600}
.steps.pk .pill::before{content:"";position:absolute;left:1px;top:9px;width:6px;
  height:6px;border:1px solid var(--mute);border-radius:50%}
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
.steps.pk{width:100%}
.steps.pk td:first-child{width:auto;text-align:left}
.steps.pk{box-sizing:border-box}
.steps.pk td{padding:9px 8px;text-align:left;overflow-wrap:anywhere}
.steps.pk td:last-child{width:1%;white-space:nowrap}
.steps.pk .pill{white-space:normal;word-break:break-word}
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

const RANK = ["準備可", "系統待ち", "要発注", "保留", "組めない"];
const worst = gs => gs.map(g => g.status)
  .sort((x, y) => RANK.indexOf(y) - RANK.indexOf(x))[0] || "";
const statusChip = s =>
  `<span class="chip${s === "準備可" ? " ok"
      : (s === "準備中" || s === "保留" ? "" : (s ? " w" : ""))}">${esc(s)}</span>`;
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

/* 1 段目: 条件。プロジェクトの中で変わらないほうは見出しに回す */
function condCard(c, byPair){
  const on = opened.has(c.id);
  const title = byPair ? c.pair : c.name;
  const sub = byPair ? c.name : "";
  /* 読み出しごとに状態を出す。片方だけ今日できる、が一覧で分かるように */
  const tags = c.gts.map(g => {
    const nm = (g.variant === g.readout ? g.readout : g.variant.split("（")[0]).trim();
    const cls = g.status === "準備可" ? " ok" : (g.status === "保留" ? "" : " w");
    return `<span class="chip${cls}">${esc(nm)} ${esc(g.status)}</span>`;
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

function allVirgin(open){
  document.querySelectorAll("#virginbody .vrow")
          .forEach(r => r.classList.toggle("open", open));
}

function count(){
  const inv = !document.getElementById("inv").hidden;
  const v = !document.getElementById("virgin").hidden;
  document.getElementById("count").textContent = v
    ? `必ず ${DATA.virgins.filter(x => x.need).length} 種 ／ 選べる ${DATA.virgins.filter(x => !x.need && x.opt).length} 種`
    : inv ? `${invRows().length} / ${DATA.inventory.length} 系統`
          : `条件 ${crossRows().length} 件`;
}
document.querySelectorAll("nav button").forEach(b => b.onclick = () => {
  document.querySelectorAll("nav button").forEach(x => x.classList.toggle("on", x === b));
  ["inv", "cross", "virgin"].forEach(k =>
    document.getElementById(k).hidden = k !== b.dataset.v);
  count(); shut();
});
["q","onlywarn","onlyrec","onlytodo"].forEach(id =>
  document.getElementById(id).addEventListener("input", drawInv));
document.addEventListener("keydown", e => { if(e.key === "Escape") shut(); });
drawInv(); drawProjs(); drawCross(); drawVirgin();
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
