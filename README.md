# ora-f

ORA（owned-row assembly）は、MPI の各ランクが自ランクの要素から作った局所 CRS を、大域行ごとに所有ランクへ集めて加算します。共有自由度の局所行には、そのランクの要素からの部分和が入ります。PETSc の `MatConvert(MATIS → MPIAIJ)` に相当します。要素分割は非重複が前提です。overlapping Schwarz のように重複領域を含めると、その寄与も重複して加算されます。

## 入力と結果

- `row_ptr` と `col_idx` は 1 始まりの局所 CRS です。行と列は同じ自由度番号を使い、`row_ptr` の末尾に非ゼロ要素数 + 1 を入れます。値は `real(real64)` で、記録順に渡します。
- `peers` は `comm` 内の 0 始まりの隣接ランクです。`halo_ptr` と `halo_lid` は 1 始まりです。各ランク対で同じ自由度を同じ順に並べ、多重共有では互いに全共有相手を登録します。隣接ランクがいなければ `peers` と `halo_lid` は長さ 0、`halo_ptr=[1]` です。長さ 0 の区間も使えます。
- 各自由度の所有ランクは 1 つです。全ランクで `owned` を省略すると、共有相手を含む最小ランクが所有します。`owned` を指定する場合は全ランクが局所行ごとの所有フラグを渡します。大域番号はランク順、各ランク内では既定で所有行の局所番号順です。`owned_order` に所有行の局所番号を各行 1 回ずつ、採番したい順に渡せます。順序を変えるときは `force_rebuild=.true.` を指定します。
- `dedup` で、symbolic で各所有行の列（自ランクの列と受け取った列）を重複なしにまとめる方法を選べます。既定の `ora_dedup_hash` はハッシュ表で重複を除いてから並べ替えます。`ora_dedup_sort` はハッシュを使わず、全候補を並べ替えて重複を除き、足し込み先を二分探索で求めます。どちらでも結果の CRS、値、加算順序は同じです。numeric の処理は変わりません。再構築せずに呼んだ場合、`dedup` は無視されます。
- `plan%row_ptr`、`plan%col_ind`、`plan%val` が所有行の CRS です。列は行内で昇順に並び、値は所有ランクの寄与、続いて `peers` の順に加算します。`offset`、`row_start:row_end`、`local_to_global`、`col_ind` は `integer(int64)` です。空の所有行範囲では `row_start=row_end+1` です。局所添字と MPI のメッセージ件数にはデフォルト整数を使います。
- `local_to_global(i)-offset` は、局所自由度 `i` の大域番号が所有行範囲内にある場合、そのランクの所有ベクトル内の添字です。右辺の加算と解の共有自由度への配布は呼び出し側で行います。

## 最小例

```fortran
use ora, only: ora_plan, ora_symbolic, ora_numeric
type(ora_plan) :: plan

! MPI 初期化後、入力配列を用意して comm の全ランクで呼ぶ。
call ora_symbolic(plan, row_ptr, col_idx, peers, halo_ptr, halo_lid, comm)
call ora_numeric(plan, values)  ! 値だけが変わるステップではこの呼び出しだけ
```

CRS 構造、ハロー、所有関係が変わったら、全ランクで `ora_symbolic` に `force_rebuild=.true.` を渡します。構造変更は自動検出しません。初回と再構築は集合操作です。`ora_numeric` も全ランクで同じ順序で呼びます。呼び出し側は MPI コミュニケータを有効に保ち、同じコミュニケータのタグ 10、11、20 で他の通信を重ねないでください。同時に使うプランには別々のコミュニケータを用意します。局所入力の不整合を検出すると `MPI_Abort` します。

## ビルドと検証

CMake 3.24 以降と MPI 対応 Fortran コンパイラを使います。インストール先を `find_package(ora-f CONFIG REQUIRED)` で探し、`ora-f::ora-f` にリンクします。Fortran モジュールと MPI はビルド時と互換性のあるものを使ってください。

```sh
cmake --preset gnu-release
cmake --build --preset gnu-release
cmake --install build/gnu-release --prefix /path/to/install/ora-f
ctest --preset gnu-release
```

Intel LLVM 用には `intel-llvm-release` と `intel-llvm-debug` があります。ローカルパスの設定には `misc/CMakeUserPresets.json.template` を使えます。Laurel ではリポジトリのルートからジョブを投入します。従来の MPM 内蔵 ORA と比較する場合は `MPM_SOURCE` に組み込み前の `MPM_F_solidWater` の絶対パスを設定してください。

```sh
mkdir -p "$LARGEDIR/ora-f"
sbatch test/test.slurm.sh
```

## 今後の課題（性能）

いずれも効果は小さい見込みです。MPM の 3D パイピング（28 ランク、1 ランク約 12 万行・790 万非ゼロ）では `ora_numeric` が 1 回約 84 ms で、線形ソルバーの準備時間 0.48 s/ステップの 2 割弱でした（2026-11-24）。

- `ora_numeric`: 自ランク分の加算を送受信の開始と `MPI_Waitall` の間に移し、通信を隠す。加算順序は変わらないのでビット一致を保てる
- `ora_numeric`: 全体のゼロ埋めを省き、各スロットの最初の寄与を代入にする。-0.0 でビットが変わりうる
- `ora_symbolic`: 短い行の列ソートを挿入ソートにする。構造の再構築が頻繁な場合だけ効く
