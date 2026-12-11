"""BDSC の系統一覧 CSV（ローカルに保存したもの）から遺伝型を抜き出して stocks.csv にまとめる。

準備（1 回だけ・ブラウザで）:
    https://bdsc.indiana.edu/stocks/stockdata.html から
      - bloomington.csv               （必須: 番号・遺伝型・染色体・コメント）
      - stockcomps_map_comments.csv   （任意: 各トランスジーンの位置 → 染色体腕 3L/2R など）
    をダウンロードして genotypes/data/ に置く。BDSC はスクリプトからの直接ダウンロードを拒否するので手動。
    データは随時更新されるので、ときどき取り直す。

使い方:
    python scrape_bdsc.py                      # stocks_input.csv を読んで stocks.csv を作り直す
    python scrape_bdsc.py 68384 39171          # 番号を直接指定（stocks.csv に追加）
    python scrape_bdsc.py --search R57C10      # 遺伝型・別名で検索して候補を表示するだけ

出力 (stocks.csv): name, bdsc, genotype, site, chromosome, transgenes, ch_all, aka, comments
    site       … 挿入サイト（attP2, VK00033 など）。複数あれば "; " 区切り
    chromosome … 各サイトの染色体（site と同じ順）
外部ライブラリ不要（標準ライブラリのみ）。
"""
import argparse
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
STOCKS_DB = DATA / "bloomington.csv"
COMPS_DB = DATA / "stockcomps_map_comments.csv"
INPUT_CSV = HERE / "bdsc_input.csv"
OUTPUT_CSV = HERE / "bdsc_stocks.csv"
FIELDS = ["name", "bdsc", "genotype", "site", "chromosome", "position", "transgenes",
          "ch_all", "aka", "comments"]

# よく使う挿入サイト → 染色体腕。stockcomps_map_comments.csv が無いときや位置が書かれていないときの補助。
KNOWN_SITES = {
    "attP18": "X", "su(Hw)attP8": "X",
    "attP40": "2L", "VK00037": "2L", "JK22C": "2L", "attP16": "2R", "VK00018": "2R", "su(Hw)attP5": "2R",
    "attP2": "3L", "VK00033": "3L", "VK00005": "3L",
    "VK00020": "3R", "VK00027": "3R", "VK00040": "3R", "ZH-86Fb": "3R",
}

# `P{...}attP2`、`PBac{...}VK00027`、`P{...}JK22C`、`P{...}14` の `}` 以降（挿入サイト・挿入番号）
_SITE_RE = re.compile(r"\}([A-Za-z0-9()\-.]+)")
_TRANSGENE_RE = re.compile(r"(?:P|PBac|M|Mi|TI)\{([^{}]*?)\}")
_ARM_RE = re.compile(r"\b(X|Y|2L|2R|3L|3R|4):\d")
_CHR_RE = re.compile(r"Chr (X|Y|2|3|4)\b")

csv.field_size_limit(10**8)


def die(msg):
    sys.exit(f"エラー: {msg}")


def load_stocks(wanted=None):
    """bloomington.csv → {番号: 行}。wanted を渡すとその番号だけ。"""
    if not STOCKS_DB.exists():
        die(f"{STOCKS_DB} がありません。README の「準備」を見てダウンロードしてください。")
    out = {}
    with STOCKS_DB.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        for r in csv.DictReader(f):
            n = (r.get("Stk #") or "").strip()
            if wanted is None or n in wanted:
                out[n] = r
    return out


_COORD_RE = re.compile(r"\b([0-9XY][LR]?):(\d+)\.\.(\d+)")
_BAND_RE = re.compile(r"Chr [0-9XY]+, ([0-9]+[A-F]\d*)")


def _position(ms, bands):
    """mapstatement → 読める位置。座標が無ければ同じバンドの他の挿入体から概算する。"""
    band = _BAND_RE.search(ms)
    c = _COORD_RE.search(ms)
    if c:
        return f"{c.group(1)} {band.group(1) + ' ' if band else ''}{int(c.group(2)) / 1e6:.2f} Mb"
    if band and band.group(1) in bands:
        arm, mb = bands[band.group(1)]
        return f"{arm} {band.group(1)} 約 {mb:.2f} Mb"
    return band.group(1) if band else ""


def load_maps(wanted):
    """stockcomps_map_comments.csv → {番号: {サイト: {"arm", "pos"}}}。無ければ空。

    mapstatement から染色体腕と位置の両方を取る。BDSC は挿入体の 8 割に塩基座標を
    書いているので、組み換えの距離計算に使える。"""
    maps = {}
    if not COMPS_DB.exists():
        return maps
    rows, seen = [], {}
    with COMPS_DB.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        for r in csv.DictReader(f):
            ms = r.get("mapstatement") or ""
            # 全系統からバンド → 座標の対応を作る（座標が無い挿入体の概算用）
            band, c = _BAND_RE.search(ms), _COORD_RE.search(ms)
            if band and c:
                seen.setdefault(band.group(1), []).append((c.group(1), int(c.group(2))))
            n = (r.get("Stk #") or "").strip()
            if n not in wanted:
                continue
            m = _SITE_RE.search(r.get("component_symbol") or "")
            if m:
                rows.append((n, m.group(1), ms))
    bands = {b: (v[0][0], sum(x[1] for x in v) / len(v) / 1e6) for b, v in seen.items()}
    for n, site, ms in rows:
        arm = _ARM_RE.search(ms) or _CHR_RE.search(ms)
        maps.setdefault(n, {})[site] = {"arm": arm.group(1) if arm else "",
                                        "pos": _position(ms, bands)}
    return maps


def site_position(site, stock_map):
    """挿入サイトの位置。分からなければ空。"""
    return (stock_map.get(site) or {}).get("pos", "")


def parse_sites(genotype):
    return list(dict.fromkeys(_SITE_RE.findall(genotype or "")))


def site_chromosome(site, genotype, ch_all, stock_map):
    if site in stock_map:
        return stock_map[site]["arm"] or KNOWN_SITES.get(site, "?")
    if site in KNOWN_SITES:
        return KNOWN_SITES[site]
    # 最後の手段: 遺伝型の ';' 区切りと "Ch # all"（例 "1;3"）の対応から染色体番号を取る
    parts = (genotype or "").split(";")
    chs = [c.strip() for c in (ch_all or "").split(";")]
    if len(parts) == len(chs):
        for p, c in zip(parts, chs):
            if "}" + site in p:
                return {"1": "X"}.get(c, c)
    return "?"


def transgene_names(genotype):
    return [inner.split("=", 1)[1] if "=" in inner else inner
            for inner in _TRANSGENE_RE.findall(genotype or "")]


def build_row(name, n, rec, stock_map):
    g = rec.get("Genotype") or ""
    sites = parse_sites(g)
    tg = transgene_names(g)
    return {
        "name": name or " / ".join(tg) or g,
        "bdsc": n,
        "genotype": g,
        "site": "; ".join(sites),
        "chromosome": "; ".join(site_chromosome(s, g, rec.get("Ch # all"), stock_map) for s in sites),
        "position": "; ".join(site_position(x, stock_map) or "?" for x in sites),
        "transgenes": "; ".join(tg),
        "ch_all": rec.get("Ch # all") or "",
        "aka": rec.get("A.K.A") or "",
        "comments": (rec.get("Stock comments") or "").replace("\r", " ").replace("\n", " "),
    }


def read_existing():
    if not OUTPUT_CSV.exists():
        return {}
    with OUTPUT_CSV.open(encoding="utf-8-sig", newline="") as f:
        return {r["bdsc"]: r for r in csv.DictReader(f)}


def write_rows(rows):
    with OUTPUT_CSV.open("w", encoding="utf-8-sig", newline="") as f:  # BOM 付き → Excel で文字化けしない
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)


def search(query):
    q = query.lower()
    hits = [r for r in load_stocks().values()
            if q in (r.get("Genotype") or "").lower() or q in (r.get("A.K.A") or "").lower()]
    for r in hits:
        print(f"{r['Stk #']:>7}  {r['Genotype']}")
    print(f"({len(hits)} 件)")


def check_names():
    """stocks.csv の name が BDSC のコメント・別名・トランスジーン名と合っているか見る。
    番号の取り違えを見つけるため。名前がどこにも出てこない場合は ?? を付けて表示する。"""
    rows = read_existing()
    if not rows:
        die(f"{OUTPUT_CSV.name} がありません。先に python scrape_bdsc.py を実行してください。")
    bad = 0
    for r in sorted(rows.values(), key=lambda r: int(r["bdsc"])):
        name = r["name"]
        hay = f"{r['comments']} {r['aka']} {r['transgenes']}"
        # `R56F03-GAL4` は前半（R56F03）で、`TKO.GS00869 (別名)` は括弧の前で照合する
        key = re.sub(r"\s*\(.*", "", name).strip()
        key = key.split("-")[0] if "-" in key else key
        ok = key.lower() in hay.lower()
        bad += not ok
        print(f"{'OK' if ok else '??'} {name:20} {r['bdsc']:>6}  {hay.strip()[:90]}")
    print(f"（{len(rows)} 件中 {bad} 件は名前が確認できません。'??' は番号の取り違えか、"
          f"BDSC が系統名を書いていないだけかもしれません）")


def ask(question, default=False):
    """y/n を聞く。入力が取れない環境（パイプ）では default を返す。"""
    suffix = " [Y/n] " if default else " [y/N] "
    try:
        a = input(question + suffix).strip().lower()
    except EOFError:
        return default
    if not a:
        return default
    return a in ("y", "yes", "はい")


def prompt(question):
    try:
        return input(question).strip()
    except EOFError:
        return ""


def find_stocks(query, stocks):
    """番号なら直接、それ以外は遺伝型・別名で検索。→ [(番号, 行)]"""
    nums = [x for x in re.split(r"[,\s]+", query) if re.fullmatch(r"\d{3,7}", x)]
    if nums:
        out = []
        for n in nums:
            if n in stocks:
                out.append((n, stocks[n]))
            else:
                print(f"  BDSC {n}: 見つからない（廃止された系統か番号の間違い）")
        return out
    q = query.lower()
    return [(r["Stk #"], r) for r in stocks.values()
            if q in (r.get("Genotype") or "").lower() or q in (r.get("A.K.A") or "").lower()]


def choose(hits, limit=20):
    """候補を見せて選ばせる。→ [(番号, 行)]"""
    for i, (n, r) in enumerate(hits[:limit], 1):
        print(f"  {i:2}. {n:>7}  {(r.get('Genotype') or '')[:88]}")
    if len(hits) > limit:
        print(f"  …他 {len(hits) - limit} 件。検索語を絞ってください")
    sel = prompt("  選ぶ（例: 1 3、空で戻る）> ")
    picked = []
    for k in re.split(r"[,\s]+", sel):
        if k.isdigit() and 1 <= int(k) <= min(len(hits), limit):
            picked.append(hits[int(k) - 1])
    return picked


def save_input(picked):
    """bdsc_input.csv に足す（作り直しても消えないように）。既にある番号は触らない。"""
    rows = []
    if INPUT_CSV.exists():
        with INPUT_CSV.open(encoding="utf-8-sig", newline="") as f:
            rows = [r for r in csv.DictReader(f) if (r.get("bdsc") or "").strip()]
    have = {r["bdsc"].strip() for r in rows}
    added = [{"name": name, "bdsc": n} for n, name in picked.items() if n not in have]
    if not added:
        return 0
    with INPUT_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "bdsc"])
        w.writeheader()
        w.writerows([{"name": r.get("name", ""), "bdsc": r["bdsc"]} for r in rows] + added)
    return len(added)


def add_stocks(picked, stocks, interactive=True, auto_yes=False):
    """選んだ系統を bdsc_stocks.csv に足し、inventory.csv にも足すか聞く。"""
    import check as ck  # 循環 import を避けるため、ここで読む

    maps = load_maps(set(picked))
    rows = read_existing()
    for n in picked:
        rows[n] = build_row(picked[n], n, stocks[n], maps.get(n, {}))
    write_rows(sorted(rows.values(), key=lambda r: int(r["bdsc"])))
    n_in = save_input(picked)
    print(f"\n→ {OUTPUT_CSV.name}（{len(rows)} 系統）"
          + (f"、{INPUT_CSV.name} に {n_in} 件追加" if n_in else ""))

    resolver = ck.Resolver(set(picked))
    plan = []
    for n in sorted(picked, key=int):
        r = rows[n]
        print(f"\nBDSC {n}  {r['name']}")
        print(f"  BDSC 表記 : {r['genotype']}")
        print(f"  位置      : {r['site']} → {r['position']}")
        have = ck.inventory_with_bdsc(n)
        if have:
            where = "、".join(h["id"] + (f"（{h['label']}）" if h["label"] else "") for h in have)
            print(f"  inventory : 既にあります → {where}")
            for h in have:
                print(f"              {h['genotype']}")
            print("              genotype は必要に応じて変えてください。")
            continue
        g = ck.inventory_genotype(n, resolver)
        label = picked.get(n) or ""
        if interactive and not label:
            label = prompt(f"  inventory での呼び名（空でよい。例 UAS-jGCaMP8f）> ")
        print(f"  inventory : 管理ラベル={n}  呼び名={label or '（空）'}")
        print(f"              genotype={g}")
        plan.append({"admin_label": n, "label": label, "genotype": g,
                     "notes": f"由来 BDSC {n}"})

    if not plan:
        print("\ninventory.csv に足すものはありません（すべて既にあります）。")
        return
    if not interactive:
        return
    if not (auto_yes or ask(f"\ninventory.csv にも追加しますか？（{len(plan)} 件）")):
        print("inventory.csv は変えませんでした。")
        return
    added = ck.append_inventory(plan)
    for a in added:
        print(f"  {a['id']}  管理ラベル={a['admin_label']}  呼び名={a['label'] or '（空）'}"
              f"  {a['genotype']}")
    print("\n★ notes は後で追加してください。"
          "（組み換えの予定、実際に手元にあるバランサー、確認した日など）")
    print(f"  {ck.INVENTORY.name} を開いて {added[0]['id']} 以降の notes 列に書き足してください。")
    print("  genotype も必要に応じて変えてください。")
    print("  書いたら python check.py で検算できます。")


def interactive(first=None):
    """番号か検索語を受け取って、手元のリストから探して追加する。"""
    stocks = load_stocks()
    print(f"手元の BDSC リスト {len(stocks)} 系統から探します。空 Enter で終了。")
    picked = {}
    while True:
        q = first or prompt("\nBDSC 番号か検索語 > ")
        first = None
        if not q:
            break
        hits = find_stocks(q, stocks)
        if not hits:
            print(f"  「{q}」に当たるものがない")
            continue
        if len(hits) == 1 and re.fullmatch(r"\d{3,7}", q.strip()):
            got = hits
        else:
            got = choose(hits)
        for n, r in got:
            picked[n] = picked.get(n) or prompt(
                f"  BDSC {n} の呼び名（部品表と inventory の両方に使う。空でよい。例 MB320C）> ")
            print(f"  追加予定: BDSC {n}")
        if picked and not ask(f"さらに探しますか？（いま {len(picked)} 件）", default=True):
            break
    if not picked:
        print("何も選ばれませんでした。")
        return
    add_stocks(picked, stocks)


def main():
    sys.stdout.reconfigure(encoding="utf-8")  # Windows コンソールでの文字化け対策
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("numbers", nargs="*",
                    help="BDSC 番号か検索語（省略時は bdsc_input.csv から作り直す）")
    ap.add_argument("--search", help="遺伝型・別名で検索して候補を表示")
    ap.add_argument("--data", help="BDSC の CSV を置いたフォルダ（既定: data/）")
    ap.add_argument("--add", action="store_true",
                    help="対話で番号・検索語から探して bdsc_stocks.csv と inventory.csv に追加")
    ap.add_argument("-y", "--yes", action="store_true",
                    help="--add の確認を聞かずに inventory.csv にも追加する")
    ap.add_argument("--check", action="store_true",
                    help="stocks.csv の name と BDSC の記載が合っているか照合（番号の取り違え探し）")
    args = ap.parse_args()
    if args.data:
        global STOCKS_DB, COMPS_DB
        STOCKS_DB = Path(args.data) / STOCKS_DB.name
        COMPS_DB = Path(args.data) / COMPS_DB.name

    if args.search:
        search(args.search)
        return

    if args.add:
        interactive(" ".join(args.numbers) or None)
        return

    if args.check:
        check_names()
        return

    if args.numbers:
        # 番号・検索語を直接渡したときは、対話で確かめながら足す
        stocks = load_stocks()
        hits = find_stocks(" ".join(args.numbers), stocks)
        if not hits:
            die(f"「{' '.join(args.numbers)}」に当たるものがない（--search で探せます）")
        if not all(re.fullmatch(r"\d{3,7}", n) for n in args.numbers):
            hits = choose(hits)
        if not hits:
            return
        add_stocks({n: "" for n, _ in hits}, stocks, auto_yes=args.yes)
        return
    else:
        with INPUT_CSV.open(encoding="utf-8-sig", newline="") as f:
            todo = [((r.get("name") or "").strip(), r["bdsc"].strip())
                    for r in csv.DictReader(f) if (r.get("bdsc") or "").strip()]
        rows = {}  # 入力ファイルから作り直す

    wanted = {n for _, n in todo}
    stocks = load_stocks(wanted)
    maps = load_maps(wanted)
    for name, n in todo:
        rec = stocks.get(n)
        if rec is None:
            print(f"BDSC {n}: 見つからない（廃止された系統か番号の間違い）")
            continue
        rows[n] = build_row(name, n, rec, maps.get(n, {}))
        print(f"BDSC {n}: {rows[n]['genotype']}  [{rows[n]['site']} → {rows[n]['chromosome']}]")

    write_rows(sorted(rows.values(), key=lambda r: int(r["bdsc"])))
    print(f"→ {OUTPUT_CSV} ({len(rows)} 系統)")
    if not COMPS_DB.exists():
        print(f"（{COMPS_DB.name} が無いので、染色体は既知サイトの表と Ch # all から推定しました）")


if __name__ == "__main__":
    main()
