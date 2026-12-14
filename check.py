"""inventory.csv を検算する。genotype を染色体ごとの部品・挿入サイト・染色体腕・
BDSC 番号に分解して画面に出し、おかしいところを指摘する。ファイルは作らない。

label の書き方（どれでもよい）:
    BDSC 68303                                … 番号だけ。遺伝型は BDSC から引く（#68303、68303 も可）
    w; UAS-Foo(attP40)/CyO; MKRS/TM6B         … サイトを括弧で
    w or yw; A (BDSC 30004), B / CyO; C / TM6B
                                              … 1 本の染色体に 2 つ書けば、それが組み換えの記録
    w; Foo-GFP/CyO; M/T                       … サイト不明でも、バランサーから染色体は決まる
    染色体の区切りは ';' でもタブでもよい。'/' の後ろはバランサー・マーカー。
    括弧の中の日本語はメモとして残す（名前からは外す）。

使い方:
    python check.py                               # inventory.csv を検算
    python check.py INV001                        # 指定した系統だけ
    python check.py --import memo.txt             # 1 行 1 系統のテキストから追加（自動採番）
    python resolve_labels.py --label "w; ..."     # 1 行だけ試す（ファイルを触らない）
    python check.py --register-unknown           # 未登録の部品を custom_stocks.csv に追記
外部ライブラリ不要。
"""
import argparse
import csv
import difflib
import re
import sys
from pathlib import Path

import scrape_bdsc as bd

HERE = Path(__file__).resolve().parent
INVENTORY = HERE / "inventory.csv"
CUSTOM_STOCKS = HERE / "custom_stocks.csv"
BDSC_STOCKS = HERE / "bdsc_stocks.csv"

# 手で書く列。label = 自分の呼び名、genotype = 遺伝型、
# admin_label = 管理ラベル（研究室のストック番号・BDSC 番号など、実物を探すための番号）
INV_FIELDS = ["id", "admin_label", "label", "stocked", "genotype", "made_by", "notes"]
# stocked … stock 化が済んでいるか。済 / 作成中 / 未着手。空は 済 とみなす
# 画面に出すだけの項目（ファイルには書き出さない）
RES_FIELDS = ["id", "admin_label", "label", "genotype", "X", "chr2", "site2", "bal2",
              "chr3", "site3", "bal3", "chr4", "bal4", "unplaced", "sources",
              "pos2", "pos3", "recombinant", "memo", "interp", "warnings"]
CUSTOM_FIELDS = ["name", "maker", "site", "chromosome", "transgenes",
                 "delivered_genotype", "order_date", "notes"]

# 背景の対立遺伝子・マーカー。部品として引かない。
BACKGROUND = {"w", "yw", "y w", "w or yw", "+", "wt", "oregon-r", "canton-s", "0"}
# 古典的なマーカー対立遺伝子。これだけが並ぶフィールドは背景（`y[1] sc[*] v[1] sev[21]` など）
MARKER_ALLELES = {
    "y", "w", "v", "sc", "sev", "f", "ry", "bw", "st", "e", "cn", "b", "pr", "px", "ca", "cu",
    "sr", "ru", "th", "red", "dn", "se", "mwh", "jv", "ly", "sb", "ser", "dr", "tb", "hu",
    "ubx", "ki", "bl", "gl", "if", "sp", "adv", "p", "iso", "sp1", "wg",
}

# バランサー・優性マーカーは名前からその染色体が分かる。label のどこに書かれていても間違えない。
# "m" = MKRS、"t" = TM3/TM6B のような研究室表記も拾う。
BAL_ARM = {
    "X": {"fm7", "fm7a", "fm7c", "fm6", "basc", "c(1)dx", "dx", "binsn", "c(1)rm"},
    "2": {"cyo", "sm6", "sm6a", "sm5", "sm1", "gla", "in(2lr)gla", "sp", "if", "bl", "adv",
          "cyo-gfp", "cyo,gfp"},
    "3": {"tm1", "tm2", "tm3", "tm6", "tm6b", "tm8", "tm9", "mkrs", "m", "t", "sb", "ser",
          "tb", "dr", "ki", "hu", "ubx", "mrs", "in(3lr)tm3"},
    "4": {"ci", "ey", "spapol", "ciD"},
}
#  CyO-TbRFP、CyO,GFP、TM6B-Tb のような派生も拾う（バランサーの名前で始まるもの）
BAL_FAMILY = {
    "X": re.compile(r"^(fm\d|c\(1\))"),
    "2": re.compile(r"^(cyo|sm\d|in\(2lr\))"),
    "3": re.compile(r"^(tm\d|in\(3lr\)|tm6)"),
}
SITE_IN_PAREN = re.compile(r"^(attp|vk\d|jk\d|zh|su\(hw\)|86f|\d+$)", re.I)
# 括弧の中が注記（名前の一部ではない）と判断する条件
ANNOTATION = re.compile(r"(bdsc|this work|自作|研究室|[ぁ-んァ-ヶ一-龠])", re.I)


def norm(s):
    """比較用: 小文字化して [ ] の中身と空白を落とす。"""
    return re.sub(r"\s+", " ", re.sub(r"\[[^\]]*\]", "", (s or ""))).strip().lower()


def balancer_arm(name):
    """バランサー・優性マーカーなら、その染色体を返す。先頭のトークンだけを見る
    （`TM6B, Tb[1]` → tm6b）。`Ubx-GAL4` のような導入遺伝子を誤判定しないよう完全一致で。"""
    n = norm(name)
    head = re.split(r"[,\s]", n, maxsplit=1)[0].strip(".")
    for arm, pats in BAL_ARM.items():
        if n in pats or head in pats:
            return arm
    for arm, pat in BAL_FAMILY.items():
        if pat.match(head):
            return arm
    return None


def is_background(name):
    """背景の対立遺伝子・バランサー・染色体異常・突然変異。導入遺伝子として引かない。
    `y[1] v[1]`（TRiP の背景）や `fru[sat15]`（対立遺伝子）を部品と間違えないため。"""
    n = norm(name)
    if not n or n in BACKGROUND or balancer_arm(n) is not None:
        return True
    if re.match(r"(df|dp|in|t|c)\(", n):          # Df(3R)… などの染色体異常
        return True
    if re.fullmatch(r"[\w()\-.]+\[[^\]]+\]", (name or "").strip()):  # fru[sat15]、Vang[stbm-6]
        return True
    toks = [t for t in re.split(r"[,\s]+", n) if t]
    return bool(toks) and all(t in MARKER_ALLELES for t in toks)


def arm_of(chrom):
    """'3L' や '2' → '3' / '2'。分からなければ None。"""
    m = re.match(r"(X|Y|2|3|4)", str(chrom or ""))
    return m.group(1) if m else None


def read_csv(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def split_list(s, seps=",;"):
    """括弧の中の区切り文字では切らない。"""
    out, cur, depth = [], "", 0
    for ch in s or "":
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch in seps and depth <= 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return [x.strip() for x in out if x.strip()]


def owned_parts():
    """手元の部品表: [(名前, site, 染色体, 由来)]"""
    parts = []
    for r in read_csv(BDSC_STOCKS):
        tg = split_list(r["transgenes"], ";")
        st = split_list(r["site"], ";")
        ch = split_list(r["chromosome"], ";")
        for i, n in enumerate(tg):
            parts.append((n, st[i] if i < len(st) else "?", ch[i] if i < len(ch) else "?",
                          f"BDSC {r['bdsc']}"))
    for r in read_csv(CUSTOM_STOCKS):
        for n in split_list(r["transgenes"], ";") or [r["name"]]:
            parts.append((n, r["site"], r["chromosome"], r["maker"]))
    return parts


def part_positions():
    """{(部品名, サイト): 位置}。bdsc_stocks.csv の position 列から。"""
    pos = {}
    for r in read_csv(BDSC_STOCKS):
        tg = split_list(r["transgenes"], ";")
        st = split_list(r["site"], ";")
        ps = split_list(r.get("position", ""), ";")
        for i, n in enumerate(tg):
            p = ps[i] if i < len(ps) else ""
            if p and p != "?":
                pos[(norm(n), st[i] if i < len(st) else "?")] = p
    return pos


POSITIONS = None


def position_of(name, site):
    global POSITIONS
    if POSITIONS is None:
        POSITIONS = part_positions()
    return POSITIONS.get((norm(name), site), "")


def parse_label(label):
    """label → [(部品リスト, バランサー文字列)]。部品は (名前, BDSC番号, サイト, メモ)。"""
    fields = [f for f in re.split(r"[;\t]", label) if f.strip()]
    out = []
    for f in fields:
        left, _, bal = f.partition("/")
        # BDSC 表記では 1 本の染色体の 2 つが空白で並ぶ（`P{..}attP2 PBac{..}VK00027`）
        left = re.sub(r"(\}[A-Za-z0-9()\-.]*)\s+(?=(?:P|PBac|M|Mi|TI)\{)", r"\1, ", left)
        comps = []
        for c in split_list(left, ","):
            # BDSC 表記そのまま（P{y[+t7.7] w[+mC]=NAME}attP2）なら、殻を外して名前とサイトを取る
            # 挿入先に対立遺伝子表記が付くこともある（`P{..=GSV1}kek1[EP-840]`）
            m = re.fullmatch(r"\s*(?:P|PBac|M|Mi|TI)\{([^{}]*)\}([A-Za-z0-9()\-.\[\]]*)\s*", c)
            if m:
                inner = m.group(1)
                comps.append(((inner.split("=", 1)[1] if "=" in inner else inner),
                              "", m.group(2), ""))
                continue
            name, num, site, memo = c, "", "", []
            # 注記の括弧だけを外す。`10xUAS(FRT.stop)myr::..` のような名前の一部は残す
            for a in re.findall(r"\(([^()]*(?:\([^()]*\))?[^()]*)\)", c):
                t = a.strip()
                if not ANNOTATION.search(t) and not SITE_IN_PAREN.match(t):
                    continue
                name = name.replace(f"({a})", " ")
                if "bdsc" in t.lower():
                    num = re.sub(r"\D", "", t)
                elif SITE_IN_PAREN.match(t):
                    site = t
                else:
                    memo.append(t)
            comps.append((re.sub(r"\s+", " ", name).strip(" ,"), num, site, "; ".join(memo)))
        out.append((comps, bal.strip()))
    return out


class Resolver:
    def __init__(self, numbers):
        self.parts = owned_parts()
        self.stocks = bd.load_stocks(numbers) if numbers else {}
        self.maps = bd.load_maps(numbers) if numbers else {}

    def from_stock(self, num, name, strict=False):
        """BDSC 番号の中から、名前が一番近い部品を選ぶ。
        strict=True（番号だけの label からの自動引き当て）では、似ていなければ採らない。"""
        rec = self.stocks.get(num)
        if rec is None:
            return None, f"BDSC {num} が bloomington.csv に無い"
        g = rec.get("Genotype") or ""
        tg, sites = bd.transgene_names(g), bd.parse_sites(g)
        if not tg:
            return None, f"BDSC {num} に導入遺伝子が無い"
        pairs = list(zip(tg, sites + ["?"] * (len(tg) - len(sites))))
        best, ratio = max(
            ((p, difflib.SequenceMatcher(None, norm(name), norm(p[0])).ratio()) for p in pairs),
            key=lambda x: x[1])
        if ratio < 0.5 and (strict or len(pairs) > 1):
            return None, (f"{name} は BDSC {num} の "
                          f"{' / '.join(p[0] for p in pairs)} のどれとも一致しない")
        ch = bd.site_chromosome(best[1], g, rec.get("Ch # all"), self.maps.get(num, {}))
        # 名前が大きく違うときは、label の呼び名を残す（`Mz19-GAL4` が `GawB` になるのを防ぐ）
        shown = best[0] if ratio >= 0.5 else f"{name}"
        note = None if ratio >= 0.5 else f"{name} = BDSC {num} の {best[0]}（{best[1]}）"
        return (shown, best[1], ch, f"BDSC {num}"), note

    def by_name(self, name, site, arm=None):
        """手元の部品表から探す。site や染色体が分かっていればそれで絞る。"""
        n = norm(name)
        cands = [p for p in self.parts if norm(p[0]) == n]
        fuzzy = False
        if not cands:
            cands = [p for p in self.parts
                     if difflib.SequenceMatcher(None, n, norm(p[0])).ratio() >= 0.85]
            fuzzy = True
        if not cands:
            return None, f"{name}: 手元の部品表に無い（--register-unknown で登録できる）"
        if site:
            cands = [p for p in cands if norm(p[1]) == norm(site)] or cands
        if arm and len(cands) > 1:
            cands = [p for p in cands if arm_of(p[2]) == arm] or cands
        # 別名の行と BDSC の行が重なることがある。中身が同じなら曖昧ではない（BDSC 側を採る）
        where = {(norm(p[1]), arm_of(p[2])) for p in cands}
        if len(where) > 1:
            opts = "、".join(sorted({f"{p[1] or '?'}/{p[2] or '?'}" for p in cands}))
            return None, f"{name}: どの挿入体か決まらない（{opts}）→ 括弧でサイトを書く"
        cands = sorted(cands, key=lambda p: not p[3].startswith("BDSC"))[:1]
        note = (f"{name} → {cands[0][0]} と解釈（名前が少し違う）" if fuzzy and
                norm(cands[0][0]) != n else None)
        return cands[0], note

    def component(self, name, num, site, default_num="", arm=None):
        if num:
            return self.from_stock(num, name)
        got, err = self.by_name(name, site, arm)
        if got is None and default_num:
            # 番号だけの label（BDSC のまま持っているもの）は、その系統から直接引く
            got2, err2 = self.from_stock(default_num, name, strict=True)
            if got2 is not None:
                return got2, err2
        return got, err


ONLY_NUM = re.compile(r"(?:bdsc\s*)?#?\s*(\d{3,7})", re.I)


def expand_bdsc_only(label, resolver):
    """label が番号だけなら、BDSC の遺伝型に置き換える。"""
    m = ONLY_NUM.fullmatch(label.strip())
    if not m:
        return label, "", None
    num = m.group(1)
    rec = resolver.stocks.get(num)
    if rec is None:
        return label, "", f"BDSC {num} が bloomington.csv に無い（番号の間違いか、廃止された系統）"
    return (rec.get("Genotype") or ""), f"BDSC {num}", None


def resolve_row(row, resolver, unknown=None):
    label, as_is, err = expand_bdsc_only(row["genotype"], resolver)
    fields = parse_label(label)
    # warn = 直すべきこと、interp = 名前をどう解釈したかの報告（問題ではない）
    warn, sources, memos, interp = ([err] if err else []), ([as_is] if as_is else []), [], []
    base = {k: "" for k in RES_FIELDS} | {
        k: row.get(k, "") for k in ("id", "admin_label", "label", "genotype")}
    if err:
        return base | {"warnings": err}, warn, []

    # 染色体は「書かれた位置」ではなく、挿入サイト → バランサー → 書かれた位置 の順に決める。
    # BDSC は何も乗っていない染色体を省いて書く（`w[1118]; P{..}attP2` の attP2 は第3）ため。
    bucket = {a: {"comps": [], "bg": [], "bal": []} for a in ("X", "2", "3", "4", "?")}
    # 部品表に染色体が入っていない部品。置き場所が決まらなくても「未確認」であって間違いではない
    nochr = set()
    for i, (comps, bal) in enumerate(fields):
        pos = ("X", "2", "3", "4")[i] if i < 4 else "?"
        field_arm = balancer_arm(bal) or (pos if len(fields) > 1 else None)
        for name, num, site, memo in comps:
            if memo:
                memos.append(f"{name}: {memo}" if name else memo)
            if is_background(name):
                bucket[balancer_arm(name) or field_arm or "X"]["bg"].append(name)
                continue
            got, e = resolver.component(name, num, site, as_is.replace("BDSC ", ""), field_arm)
            if got is None:
                warn.append(e)
                bucket[field_arm or "?"]["comps"].append((name, site or "?", ""))
                if unknown is not None:
                    unknown.append((name, site, field_arm or "?", row["id"]))
                continue
            if e:
                interp.append(e)
            pname, psite, pch, psrc = got
            psite = site or psite or "?"
            if not (arm_of(pch) or field_arm):
                nochr.add(pname)
            bucket[arm_of(pch) or field_arm or "?"]["comps"].append(
                (pname, psite, position_of(pname, psite)))
            sources.append(psrc)
        for b in split_list(bal, ","):
            bucket[balancer_arm(b) or field_arm or "X"]["bal"].append(b)

    out, recomb = dict(base), []
    for arm, d in bucket.items():
        seen = {}
        for n, s, _ in d["comps"]:
            if s and s != "?" and s in seen:
                warn.append(f"第{arm}: {seen[s]} と {n} がどちらも {s} → 同じ染色体には乗れない")
            seen[s] = n
        if len(d["comps"]) > 1:
            recomb.append(f"第{arm}")
        names = ", ".join([n for n, _, _ in d["comps"]] + d["bg"])
        if arm == "?":
            out["unplaced"] = names
            if names and all(n in nochr for n, _, _ in d["comps"]) and not d["bg"]:
                interp.append(f"染色体未確認: {names}"
                              "（部品表に染色体が入っていない。"
                              "分かったら custom_stocks.csv に書く）")
            elif names:
                warn.append(f"染色体が決まらない: {names}（label に ';' で染色体を書くと決まる）")
        elif arm == "X":
            out["X"] = f"{names} / {', '.join(d['bal'])}" if d["bal"] else names
        else:
            out["chr" + arm] = names
            out["site" + arm] = "; ".join(s for _, s, _ in d["comps"])
            out["pos" + arm] = "; ".join(p or "?" for _, _, p in d["comps"])
            out["bal" + arm] = ", ".join(d["bal"])

    out["sources"] = "; ".join(dict.fromkeys(sources))
    out["recombinant"] = "、".join(recomb)  # 1 本に 2 つ以上 → 組み換え体
    out["memo"] = " | ".join(memos)
    out["interp"] = " | ".join(i for i in interp if i)
    out["warnings"] = " | ".join(w for w in warn if w)
    return out, [w for w in warn if w], [i for i in interp if i]


def numbers_in(labels):
    """label に出てくる BDSC 番号を集める（括弧内の注記と、番号だけの label の両方）。"""
    nums = {m for lab in labels for m in re.findall(r"bdsc\s*#?\s*(\d+)", lab, re.I)}
    for lab in labels:
        m = ONLY_NUM.fullmatch(lab.strip())
        if m:
            nums.add(m.group(1))
    return nums


def write_inventory(rows):
    with INVENTORY.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=INV_FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in INV_FIELDS})


def import_labels(path):
    """1 行 1 系統のテキストを inventory.csv に追加する。
    `呼び名<TAB>w; ...` のように前に自分の呼び名を書いてもよい。"""
    lines = [l.rstrip() for l in Path(path).read_text(encoding="utf-8").splitlines()]
    rows = read_csv(INVENTORY)
    have = {r["genotype"].strip() for r in rows}
    nextid = max([int(re.sub(r"\D", "", r["id"]) or 0) for r in rows] or [0]) + 1
    added = 0
    for l in lines:
        l = l.strip()
        if not l or l.startswith("#") and not ONLY_NUM.fullmatch(l):
            continue
        label = ""
        m = re.match(r"^(\S+)\t+(.*)$", l)
        if m:
            label, l = m.group(1), m.group(2).strip()
        if l in have:
            print(f"  （同じ遺伝型が既にある、飛ばす）{l[:60]}")
            continue
        rows.append({"id": f"INV{nextid:03d}", "label": label, "genotype": l})
        have.add(l)
        nextid += 1
        added += 1
    write_inventory(rows)
    print(f"{INVENTORY.name} に {added} 系統を追加（計 {len(rows)}）")


def register_unknown(unknown):
    """未登録の部品を custom_stocks.csv に追記する。サイトは空（後で埋める）。"""
    rows = read_csv(CUSTOM_STOCKS)
    have = {(norm(r["name"]), arm_of(r["chromosome"]) or "?") for r in rows}
    added = []
    for name, site, arm, src in unknown:
        key = (norm(name), arm)
        if not name or key in have:
            continue
        have.add(key)
        rows.append({"name": name, "maker": "要確認", "site": site,
                     "chromosome": arm if arm != "?" else "",
                     "transgenes": name, "delivered_genotype": "", "order_date": "",
                     "notes": f"{src} の遺伝型から自動登録。サイト未確認"})
        added.append(f"{name}（第{arm}）")
    with CUSTOM_STOCKS.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CUSTOM_FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in CUSTOM_FIELDS})
    print(f"{CUSTOM_STOCKS.name} に {len(added)} 部品を追記:")
    for a in added:
        print(f"    {a}")
    if added:
        print("  → site 列（と由来）を後で埋めてください。")


MARKER_CANON = {"cyo": "CyO", "cyotbrfp": "CyO-TbRFP", "t": "TM6B", "tm6b": "TM6B",
                "m": "MKRS", "mkrs": "MKRS", "sp": "Sp", "tm3": "TM3", "tm2": "TM2",
                "sm6a": "SM6a", "sm6": "SM6", "fm7c": "FM7c", "fm7a": "FM7a"}


def canon_marker(t):
    """バランサー・優性マーカーを決めた表記に。部品名はそのまま返す。"""
    t = (t or "").strip()
    return MARKER_CANON.get(t.lower(), t)


def simple_markers(s):
    """古典マーカーの対立遺伝子番号を省く（y[1] w[1118] → y w）。他はそのまま
    （Vang[stbm-6] のような対立遺伝子は落とさない）。"""
    def one(m):
        return m.group(1) if m.group(1).lower() in MARKER_ALLELES else m.group(0)
    return re.sub(r"\s+", " ", re.sub(r"([A-Za-z0-9()\-.]+)\[[^\]]*\]", one, s or "")).strip()


def meaning(genotype, resolver):
    """遺伝型を解決した中身。書き方を変えても意味が同じかを照合するため。"""
    out, _, _ = resolve_row({"id": "-", "admin_label": "", "label": "", "genotype": genotype},
                            resolver)
    key = []
    for arm in ("X", "2", "3", "4"):
        comps = out.get("X" if arm == "X" else "chr" + arm, "")
        # 「+」は「その染色体には何も乗っていない」の意味。書くか省くかは意味を変えない
        names = tuple(sorted(canon_marker(simple_markers(c))
                             for c in comps.split(",") if c.strip() and c.strip() != "+"))
        sites = tuple(sorted(x.strip() for x in (out.get("site" + arm) or "").split(";")
                             if x.strip()))
        key.append((arm, names, sites, canon_marker((out.get("bal" + arm) or "").split(",")[0])))
    return tuple(key) + (out.get("unplaced", ""),)


ALLELE_ONLY = re.compile(r"[A-Za-z0-9()\-.]+\[[^\]]*\]")


def inlinable(site):
    """括弧に書いても読み戻せるサイトか。裸の番号（14、5J、2）や遺伝子名（Mz19）は不可。"""
    return bool(SITE_IN_PAREN.match(site)) and not re.fullmatch(r"\d+[A-Za-z]?", site)


def inventory_genotype(num, resolver=None):
    """BDSC 番号 → inventory.csv に書く遺伝型。

    読み戻して同じ意味にならない書き方になるときは `BDSC <番号>` のままにする。
    番号だけでも check.py が中身を展開できるので、情報は落ちない。"""
    num = str(num).strip()
    plain = f"BDSC {num}"
    resolver = resolver or Resolver({num})
    out, warn, _ = resolve_row({"id": "-", "admin_label": "", "label": "", "genotype": plain},
                               resolver)
    if warn:
        return plain
    fields = []
    for arm in ("X", "2", "3", "4"):
        if arm == "X":
            fields.append(simple_markers(out.get("X", "")).replace(" / ", "/"))
            continue
        names = [c.strip() for c in (out.get("chr" + arm) or "").split(",") if c.strip()]
        sites = [x.strip() for x in (out.get("site" + arm) or "").split(";")]
        bals = [canon_marker(b) for b in split_list(out.get("bal" + arm, ""), ",")]
        # 「TM6B, Tb[1]」の Tb[1] は TM6B の見た目のマーカーなので落とす
        bal = ", ".join([b for b in bals if not ALLELE_ONLY.fullmatch(b)] or bals)
        txt = []
        for i, n in enumerate(names):
            s = sites[i] if i < len(sites) else ""
            if s and s != "?" and not inlinable(s):
                return plain  # サイトを書き残せない → 番号のままが確か
            txt.append(f"{canon_marker(n)}({s})" if s and s != "?" else canon_marker(n))
        body = ", ".join(txt)
        fields.append(f"{body or '+'}/{bal}" if bal else body)
    while fields and not fields[-1]:
        fields.pop()
    g = "; ".join(f or "+" for f in fields)
    if not g or meaning(g, resolver) != meaning(plain, resolver):
        return plain
    return g


def inventory_with_bdsc(num):
    """inventory.csv の中でその BDSC 番号を参照している行。既にあるかの判定用。
    label・genotype・notes のどこに書いてあっても見つける。"""
    num = str(num).strip()
    pat = re.compile(r"\b" + re.escape(num) + r"\b")
    return [r for r in read_csv(INVENTORY)
            if (r.get("admin_label") or "").strip() == num
            or (r.get("label") or "").strip() == num
            or pat.search(r.get("notes") or "") or pat.search(r.get("genotype") or "")]


def append_inventory(entries):
    """[{admin_label, label, genotype, notes}] を inventory.csv の末尾に足して、足した行を返す。"""
    rows = read_csv(INVENTORY)
    used = [int(m.group(1)) for r in rows
            if (m := re.fullmatch(r"INV(\d+)", (r.get("id") or "").strip()))]
    n, added = max(used, default=0), []
    for e in entries:
        n += 1
        added.append({"id": f"INV{n:03d}", "admin_label": e.get("admin_label", ""),
                      "label": e.get("label", ""),
                      "genotype": e["genotype"], "made_by": "", "notes": e.get("notes", "")})
    rows += added
    with INVENTORY.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=INV_FIELDS)
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in INV_FIELDS} for r in rows)
    return added


def site_labels(sites, positions):
    """挿入サイトを位置つきで。「2」「5J」のような裸の番号は部位特異的でない挿入体の
    通し番号なので、ランディングサイトと区別して書く。"""
    pos = [p.strip() for p in (positions or "").split(";")]
    labels = []
    for i, x in enumerate(s.strip() for s in sites.split(";")):
        p = pos[i] if i < len(pos) else ""
        if re.fullmatch(r"[0-9]+[A-Za-z]?", x):
            labels.append(f"ランダム挿入 {x}" + (f" {p}" if p and p != "?" else "（位置不明）"))
        else:
            labels.append(f"{x} {p}" if p and p != "?" else x)
    return "; ".join(labels)


def show(out, warn, interp=()):
    tag = "/".join(x for x in (out["id"], out["label"], out["admin_label"]) if x)
    print(f"\n[{tag}] {out['genotype'][:86]}")
    if out["X"]:
        print(f"  第X: {out['X']}")
    for arm in ("2", "3", "4"):
        c, s, b = out.get("chr" + arm, ""), out.get("site" + arm, ""), out.get("bal" + arm, "")
        if not (c or b):
            continue
        line = f"  第{arm}: {c or '-'}"
        if s and s.strip("?; "):
            line += f"   [{site_labels(s, out.get('pos' + arm, ''))}]"
        if b:
            line += f"   / {b}"
        print(line)
    if out["unplaced"]:
        print(f"  染色体不明: {out['unplaced']}")
    if out["recombinant"]:
        print(f"  組み換え: {out['recombinant']}")
    if out["sources"]:
        print(f"  由来: {out['sources']}")
    if out["memo"]:
        print(f"  メモ: {out['memo']}")
    for i in interp:
        print(f"  · {i}")
    for w in warn:
        print(f"  ! {w}")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ids", nargs="*", help="指定した id だけ表示")
    ap.add_argument("--import", dest="imp", help="1 行 1 系統のテキストを inventory.csv に追加")
    ap.add_argument("--label", help="遺伝型を 1 つだけ試す（ファイルは触らない）")
    ap.add_argument("--register-unknown", action="store_true",
                    help="未登録の部品を custom_stocks.csv に追記する")
    ap.add_argument("-w", "--warn-only", action="store_true",
                    help="警告のある系統だけ出す")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="注記も最後にまとめて出す")
    args = ap.parse_args()

    if args.imp:
        import_labels(args.imp)

    if args.label:
        rows = [{"id": "(試し)", "admin_label": "", "label": "", "genotype": args.label}]
    else:
        rows = read_csv(INVENTORY)
        if args.ids:
            only = {a.upper() for a in args.ids}
            rows = [r for r in rows if r["id"].upper() in only or r.get("admin_label") in only]
    if not rows:
        sys.exit("エラー: 対象の系統がありません。")

    resolver = Resolver(numbers_in([r["genotype"] for r in rows]))
    unknown = [] if args.register_unknown else None
    bad, notes = [], []
    for r in rows:
        out, warn, interp = resolve_row(r, resolver, unknown)
        tag = "/".join(x for x in (out["id"], out["label"], out["admin_label"]) if x)
        bad += [(tag, w) for w in warn]
        notes += [(tag, i) for i in interp]
        if not args.warn_only or warn:
            show(out, warn, interp)

    print("\n" + "=" * 60)
    print(f"{len(rows)} 系統 / 警告 {len(bad)} 件 / 注記 {len(notes)} 件")
    for tag, w in bad:
        print(f"  ! {tag}: {w}")
    if notes and (args.verbose or not bad):
        print("\n注記（直す必要はない。名前をどう解釈したか）")
        for tag, i in notes:
            print(f"  · {tag}: {i}")
    elif notes:
        print(f"  （注記 {len(notes)} 件は -v で見られます）")

    if unknown:
        print()
        register_unknown(unknown)


if __name__ == "__main__":
    main()
