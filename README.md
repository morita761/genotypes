# genotypes

ショウジョウバエの系統と交配を CSV で持ち、**遺伝型を染色体ごとに分解して検算し、1 枚の HTML にする**
ためのスクリプト。外部ライブラリは使わない（Python 3 の標準ライブラリのみ）。

ここに入っているのは**仕組みだけ**。系統の中身は手元の CSV に置く（このリポジトリには含めない）。
`templates/` に空の雛形がある。

```
templates/ を各位置にコピー  →  CSV を手で書く  →  check.py で検算  →  build_site.py で HTML
```

## ファイル

| | |
|---|---|
| `check.py` | `inventory.csv` の遺伝型を部品・挿入サイト・染色体腕・位置に分解して検算する。書き込まない |
| `build_site.py` | `inventory.csv` と `crosses/` から `site/index.html` を作る |
| `scrape_bdsc.py` | BDSC の公開 CSV から遺伝型を引いて `bdsc_stocks.csv` を作る |
| `templates/` | CSV の雛形（列と書き方の見本） |

## 準備

BDSC の公開データを 1 回だけ手で落として `data/` に置く。

1. <https://bdsc.indiana.edu/stocks/stockdata.html> を開く
2. `bloomington.csv`（必須）と `stockcomps_map_comments.csv`（任意・挿入位置が入る）を保存
3. `data/` に置く

BDSC はスクリプトからの直接取得を受け付けないので、ここは手で行う。

```powershell
Copy-Item -Recurse templates\* .
python scrape_bdsc.py --add 32222
python check.py
python build_site.py --open
```

## CSV の書き方

### `inventory.csv` — 手元の系統

| 列 | 内容 |
|---|---|
| `id` | 管理番号（`INV001` …）。交配の表からはこれで参照する |
| `admin_label` | 管理ラベル。実物を探すための番号（研究室のストック番号、BDSC 番号など） |
| `label` | 自分の呼び名。遺伝型を思い出すための名前。管理ラベルと同じになるなら空でよい |

呼び名の中の区切りは 2 種類あって、意味が違う。

```
A; B      同じ個体の中の染色体の区切り。遺伝型と同じ読み方
A × B     掛け合わせた親 2 つ。まだ自分の番号が無いものに使う
```
| `stocked` | stock 化が済んでいるか。`済` / `作成中` / `未着手`。空は `済` とみなす |
| `genotype` | 遺伝型。下記 |
| `made_by` | 作った人 |
| `notes` | メモ。自由 |

`genotype` は `X; 第2; 第3` の順で、`/` の後ろがバランサー。

```
BDSC 68303                                 番号だけでよい。遺伝型は BDSC から引く
w; UAS-Foo(attP40)/CyO; MKRS/TM6B          サイトは括弧に書く
w; A (BDSC 30004), B / CyO; C / TM6B       1 本に 2 つ書けば、それが組み換えの記録
w; Foo-GFP/CyO; M/T                        サイト不明でも、バランサーから染色体は決まる
```

染色体は**書かれた位置ではなく、挿入サイト → バランサー → 書かれた位置**の順に決める。
BDSC は何も乗っていない染色体を省いて書くため（`w[1118]; P{..}attP2` の `attP2` は第3）。

BDSC に無い部品は `custom_stocks.csv` に登録する。`python check.py --register-unknown` が
未登録の部品を拾って追記するので、あとから `site` 列を埋める。

### `crosses/` — 交配を 3 段で持つ

```
conditions.csv   1 行 = 実験条件        何を見たいのか
genotypes.csv    1 行 = 最終遺伝型      読み出しごとに分かれる
steps.csv        1 行 = 掛け合わせ 1 段  ♀ × ♂ と、選ぶ個体
```

`genotypes.csv` と `steps.csv` は `condition` と `variant` の 2 列で上につながる。

## バージン取り

`steps.csv` の `mother` を集めて、系統ごとに「何段ぶん、何匹採るか」を出す。台帳は作らない。

```
系統の瓶から採る             瓶を空にして、羽化したてを採る
交配の瓶から採る（選りながら）    マーカーで選びながら採る
まだ stock 化が済んでいない    inventory にはあるが stocked が 済 ではない
inventory にも無い           発注・依頼待ち
```

`stocked` が `済` でないものは、瓶がまだ無いので系統として数えない。
先にその系統を作る交配を済ませる。

- `need_f` 列が空なら 1 交配あたり ♀10。段ごとに変えたいときだけ書く
- `swap` が立っている段は♀♂どちらから組んでもよい。母にも父にも登録して、
  「必ず採る分」と「どちらかを選べばよい分」を分けて数える。
  全部「選べる」だけの系統は、相手から採ればバージンを採らずに済む
- 注記にホモの指定があれば、どちらの親に掛かるかを照合して出す
- `保留`・`組めない` の段は数えない

羽化からバージンとして使える時間は 25℃ で 8 時間、18℃ で 16 時間ほど。

## 検算で見るもの

- **同じ挿入サイトが 1 本の染色体に 2 つ**ないか（組めない遺伝型）
- 部品が部品表にあるか、どの挿入体か決まるか
- 1 本に 2 つ以上 → 組み換え体として印を付け、**両者の塩基座標から距離**を出す

交配を設計するときは、次を守る。

- **♂には減数分裂の組み換えが無い。** 作った組み換え染色体は♂で運ぶ
- **♀に持たせるなら必ずバランサーで受ける。** 組み換え体を `+` と対で♀に持たせると一代で崩れる
- **息子の X は必ず母由来。** 母を X ホモにしておけば、息子は数えずとも確実に持つ
- バランサーのマーカーで選ぶときは、**同じマーカーが両親から来うる**ことを確かめる

## 使い方

```powershell
python check.py                      # 全部を検算
python check.py -w                   # 警告のあるものだけ
python check.py --label "w; ..."     # 1 行だけ試す（ファイルを触らない）
python check.py --register-unknown   # 未登録の部品を custom_stocks.csv に追記

python scrape_bdsc.py --search R57C10   # 遺伝型・別名で探す
python scrape_bdsc.py --add             # 対話で選んで inventory まで足す
python scrape_bdsc.py --check           # 呼び名と BDSC の記載が合っているか照合

python build_site.py --open          # HTML を作って開く
```

CSV はすべて BOM 付き UTF-8 で読み書きする（Excel で開いても文字化けしない）。
