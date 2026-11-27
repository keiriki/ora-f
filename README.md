# ora-f

ORA（owned-row assembly）は、PETSc の `MatConvert(MATIS → MPIAIJ)` に相当する Fortran/MPI ライブラリです。各ランクが自ランクの要素だけから作った局所 CRS を受け取り、大域行ごとに所有ランクへ集めて加算します。共有自由度の局所行には、そのランクの要素からの部分和だけを入れておきます。

要素分割は非重複が前提です。overlapping Schwarz のように重複領域を含めると、その寄与も重複して加算されます。

## 最小例

```fortran
use ora, only: ora_plan, ora_symbolic, ora_numeric
type(ora_plan) :: plan

! MPI 初期化後、入力配列を用意して comm の全ランクで呼ぶ。
call ora_symbolic(plan, row_ptr, col_idx, peers, halo_ptr, halo_lid, comm)
call ora_numeric(plan, values)  ! 値だけが変わるステップではこの呼び出しだけ
```

## 入力

- `row_ptr`, `col_idx`: 1 始まりの局所 CRS。行と列は同じ局所自由度番号を使い、`row_ptr` の末尾は非ゼロ要素数 + 1。
- `values`: `real(real64)` の値を `col_idx` と同じ順に渡す。
- `peers`: `comm` 内の隣接ランク（0 始まり）。
- `halo_ptr`, `halo_lid`: 隣接ランクごとの共有自由度（1 始まり）。ランク対の両側で同じ自由度を同じ順に並べる。3 ランク以上で共有する自由度は、全共有相手を互いに登録する。隣接ランクがなければ `peers` と `halo_lid` は長さ 0、`halo_ptr=[1]`。長さ 0 の区間も使える。

## 省略可能な引数（`ora_symbolic`）

- `owned`: 局所行ごとの所有フラグ。各自由度の所有ランクは 1 つ。指定するなら全ランクで渡す。全ランクで省略すると、共有相手を含む最小ランクが所有する。
- `owned_order`: 所有行の局所番号を、採番したい順に各 1 回ずつ並べる。省略時は局所番号順。
- `force_rebuild`: `.true.` で再構築する。CRS 構造、ハロー、所有関係、`owned_order` を変えたら全ランクで指定する。構造変更は自動検出しない。
- `dedup`: 所有行の列を重複なしにまとめる方法。既定の `ora_dedup_hash` はハッシュ表、`ora_dedup_sort` は全候補のソートと二分探索を使う。結果の CRS、値、加算順序はどちらも同じ。再構築しない呼び出しでは無視される。

## 結果

- `plan%row_ptr`, `plan%col_ind`, `plan%val`: 所有行の CRS。列は行内で昇順。値は所有ランク自身の寄与、続いて `peers` の順に加算する。
- 大域番号はランク順に振り、所有行範囲は `plan%row_start:plan%row_end`（`plan%offset = row_start-1`）。所有行がなければ `row_start=row_end+1`。
- `plan%local_to_global(i)`: 局所自由度 `i` の大域番号。所有行範囲内なら `local_to_global(i)-offset` が所有ベクトル内の添字になる。右辺の加算と、解の共有自由度への配布は呼び出し側で行う。
- `offset`, `row_start`, `row_end`, `local_to_global`, `col_ind` は `integer(int64)`。局所添字と MPI のメッセージ件数はデフォルト整数。

## 使用上の注意

- 初回と再構築の `ora_symbolic` は集合操作。`ora_numeric` も全ランクで同じ順に呼ぶ。
- 呼び出し側は MPI コミュニケータを有効に保ち、同じコミュニケータのタグ 10、11、20 で他の通信を重ねない。同時に使うプランには別々のコミュニケータを用意する。
- 局所入力の不整合を検出すると `MPI_Abort` する。

## ビルドと検証

CMake 3.24 以降と MPI 対応 Fortran コンパイラを使います。

```sh
cmake --preset gnu-release
cmake --build --preset gnu-release
ctest --preset gnu-release
cmake --install build/gnu-release --prefix /path/to/install/ora-f
```

Intel LLVM 用には `intel-llvm-release` と `intel-llvm-debug` があります。ローカルパスの設定には `misc/CMakeUserPresets.json.template` を使えます。

利用側では `find_package(ora-f CONFIG REQUIRED)` で探し、`ora-f::ora-f` にリンクします。Fortran モジュールと MPI はビルド時と互換性のあるものを使ってください。

Laurel では、リポジトリのルートからテストジョブを投入します。従来の MPM 内蔵 ORA とのビット一致も確認する場合は、`MPM_SOURCE` に組み込み前の `MPM_F_solidWater` の絶対パスを設定してから投入します。

```sh
mkdir -p "$LARGEDIR/ora-f"
sbatch test/test.slurm.sh
```

## 今後の課題（性能）

次の改善案は、いずれも効果が小さい見込みです。MPM の 3D パイピング（28 ランク、1 ランク約 12 万行・790 万非ゼロ）では `ora_numeric` が 1 回約 84 ms で、線形ソルバーの準備時間 0.48 s/ステップの 2 割弱でした（2026-11-24）。

- `ora_numeric`: 自ランク分の加算を送受信の開始と `MPI_Waitall` の間に移し、通信を隠す。加算順序は変わらないのでビット一致を保てる。
- `ora_numeric`: 全体のゼロ埋めを省き、各スロットの最初の寄与を代入にする。-0.0 でビットが変わりうる。
- `ora_symbolic`: 短い行の列ソートを挿入ソートにする。構造の再構築が頻繁な場合だけ効く。
