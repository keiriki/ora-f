# ora-f

ORA（owned-row assembly）は、PETSc の `MatConvert(MATIS → MPIAIJ)` に相当する Fortran/MPI ライブラリです。各ランクが自ランクの要素だけから作った局所 CRS を受け取り、大域行ごとに所有ランクへ集めて加算します。

流れと使い方の勘所を図で説明したページが `docs/pages/index.html` にあります。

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

- `row_ptr`, `col_idx`: 1 始まりの局所 CRS。行と列は同じ局所自由度番号を使い、`row_ptr` の末尾は非ゼロ要素数 + 1。共有自由度の行には、自ランクの要素からの部分和だけを入れる。
- `values`: `real(real64)` の値を `col_idx` と同じ順に渡す。
- `peers`: `comm` 内の隣接ランク（0 始まり）。各ランクを 1 回ずつ並べる。
- `halo_ptr`, `halo_lid`: 隣接ランクごとの共有自由度（1 始まり）。各区間では自由度を 1 回ずつ登録し、ランク対の両側で同じ自由度を同じ順に並べる。3 ランク以上で共有する自由度は、全共有相手を互いに登録する。隣接ランクがなければ `peers` と `halo_lid` は長さ 0、`halo_ptr=[1]`。共有自由度が 0 個の隣接ランクがあってもよい。
- `comm`: イントラコミュニケータ。`use mpi` の整数ハンドルで渡す（`mpi_f08` なら `comm%MPI_VAL`）。

## 省略可能な引数（`ora_symbolic`）

- `owned`: 局所行ごとの所有フラグ。各自由度の所有ランクは 1 つ。指定するなら全ランクで渡す。省略時は `ora_owner_min_rank` で所有ランクを決める。
- `owned_order`: 所有行の局所番号を、採番したい順に各 1 回ずつ並べる。省略時は局所番号順。
- `force_rebuild`: `.true.` で再構築する。2 回目以降の呼び出しは、これを指定しないと何もせずに戻る。CRS 構造、ハロー、所有関係、`owned_order`、`comm` を変えたら全ランクで指定する。構造変更は自動検出しない。
- `dedup`: 所有行の列を重複なしにまとめる方法。`ora_dedup_hash`（既定）はハッシュ表、`ora_dedup_sort` は全候補のソートと二分探索を使う。ただし、列の候補（自ランクの列、続いて受信した列）が昇順の並び 16 本以下に分かれる行は、どちらを指定しても並びの先頭を比べる 1 回の走査でまとめる。定数は `use ora` から取り込む。どちらの方法でも、結果の CRS、値、加算順序は同じ。
- `ncomponent`: 節点あたりの成分数。指定すると、行列を節点グラフと成分の結合表に分解し、節点単位で symbolic を行ってから自由度単位に展開する。全ランクで同じ値を渡す。省略時と 1 のときは自由度単位で処理する。結果の CRS、値、加算順序は省略時と同じ。詳細は次節。

## 節点単位の symbolic（`ncomponent`）

4 成分の流体 FEM のように、1 つの節点グラフを成分間で共有する行列で `ora_symbolic` を速くします。ハッシュとソートの対象が、自由度単位の非ゼロ数から節点グラフの辺数に減ります。次の条件を全ランクで満たすときに使われます。

- 局所行とハローが `ora_owner_split` と同じ並びである（局所行は成分ごとにまとめ、ハローの各区間は同じ節点列を成分ごとに繰り返す）。
- 節点の全成分を同じランクが所有する。
- `owned_order` が、所有節点ごとに全成分を続けて並べている。`owned_order` を省略すると成分ごとの番号になるため、対象外になる。
- 成分 c の行が成分 d の列を持つかどうかが、全節点・全ランクで共通である。行の中では、どの成分の列も同じ節点を同じ順に並べている。成分の並べ方は問わない。

1 つでも満たさなければ、全ランクで省略時と同じ処理に切り替わります。どちらを使ったかは `plan%blocked` で分かります（節点単位なら `.true.`）。

## 所有マスクの作成（`ora_owner_mask`）

`ora_owner_mask(peers, halo_ptr, halo_lid, rank, owned, rule, ncomponent, info)` は、通信せずに局所行数と同じ長さの論理配列 `owned` を埋めます。`rank` は `peers` と同じコミュニケータでの自ランク番号です。作成したマスクは `ora_symbolic` の `owned=` に渡します。既存プランの所有関係を変える場合は、全ランクで `force_rebuild=.true.` を指定します。

- `ora_owner_min_rank`（`rule` の既定値）では、各自由度を自ランクと共有相手のうち最小のランクが所有する。
- `ora_owner_split` では、隣接ランクごとに、その 2 ランクだけで共有する節点をハロー順に数える。前半（端数切り捨て）は小さいランク、残りは大きいランクが所有する。節点の全成分は同じランクに置く。3 ランク以上で共有する節点は最小ランクが所有する。

`ncomponent` は節点あたりの成分数で、`ora_owner_split` でのみ使います。既定値は 1 です。局所行は成分ごとにまとめ、各成分内で同じ節点順に並べます。ランク対の両側で共有節点を同じ順に並べ、各ハロー区間でその節点列を成分ごとに繰り返します。

`info` を渡すと下表の値が返ります。省略時に入力エラーを検出すると `error stop` します。

| `info` | 意味 |
| --- | --- |
| 0 | 成功 |
| 1 | 未知の所有規則 |
| 2 | `ncomponent` が 1 未満 |
| 3 | 局所行数が `ncomponent` で割り切れない |
| 4 | ハロー区間の長さが `ncomponent` で割り切れない |
| 5 | ハロー区間内の局所番号が成分ごとの範囲に収まっていない |
| 6 | ハロー区間内の節点列が成分間で一致しない |
| 7 | `halo_lid` が局所行番号の範囲外 |
| 8 | `halo_ptr` の長さまたは内容が不正 |

## 結果

- `plan%row_ptr`, `plan%col_ind`, `plan%val`: 所有行の CRS。`col_ind` は大域番号で、行内で昇順。`val` は `ora_numeric` が埋める。自ランクの寄与を先に、続いて隣接ランクからの寄与を `peers` の順に加算する。
- 大域番号は 1 始まりで、ランク順に振る。所有行範囲は `plan%row_start:plan%row_end`（`plan%offset = row_start-1`）。所有行がなければ `row_start=row_end+1`。
- `plan%local_to_global(i)`: 局所自由度 `i` の大域番号。所有行範囲内なら、`local_to_global(i)-offset` が所有行だけを持つ局所ベクトルでの添字になる。右辺の加算と、解を共有自由度へ配る処理は呼び出し側で行う。
- `ora_symbolic` の後、`plan%row_ptr`、`plan%col_ind`、`plan%local_to_global` は呼び出し側が `move_alloc` で取り出してよい。`ora_numeric` はプランの内部の配列と `plan%val` だけを使う。`plan%val` を取り出した場合は、`ora_numeric` の前に同じ長さで戻す。
- `offset`, `row_start`, `row_end`, `local_to_global`, `col_ind` は `integer(int64)`。`plan%row_ptr` などの局所添字はデフォルト整数で、局所の非ゼロ数や隣接ランクごとの送受信要素数がその範囲を超えると `MPI_Abort` する。

## 使用上の注意

- 初回と再構築の `ora_symbolic` は集団通信を含む。`ora_numeric` も含め、全ランクで同じ順に呼ぶ。複数のプランが同じコミュニケータを使ってもよいが、その場合もプランをまたいだ呼び出し順を全ランクでそろえる。スレッドから並行して呼ぶ場合は、プランごとに別のコミュニケータを使う。
- 呼び出し側は MPI コミュニケータを有効に保つ。ORA の呼び出し中、同じコミュニケータでタグ 10、11、20 または `MPI_ANY_TAG` の受信を待たせておかない。
- `ora_symbolic` と `ora_numeric` は、入力の不整合を検出すると `MPI_Abort` する。`MPI_Abort` できない場合（`ora_symbolic` より前の `ora_numeric` 呼び出しなど）は `error stop` する。

## ビルドと検証

CMake 3.24 以降と MPI 対応 Fortran コンパイラを使います。テストは 4 ランクで実行します。

```sh
cmake --preset gnu-release
cmake --build --preset gnu-release
ctest --preset gnu-release
cmake --install build/gnu-release --prefix /path/to/install/ora-f
```

プリセットはほかに `gnu-debug`、`intel-llvm-release`、`intel-llvm-debug` があります。コンパイラやインストール先のパスは、`misc/CMakeUserPresets.json.template` をリポジトリのルートに `CMakeUserPresets.json` としてコピーして設定できます。テンプレートには configure プリセットしかないので、ビルドとテストは `cmake --build build/local-intel`、`ctest --test-dir build/local-intel` で行います。

`-DORA_NONTEMPORAL=ON`（既定は `OFF`）にすると、`ora_numeric` が局所の値をそのまま写す連続した区間を、キャッシュを通さない書き込みで `val` に書きます。x86-64 と C コンパイラ（例: `-DCMAKE_C_COMPILER=icx`）が要ります。結果のビットは変わりません。Laurel の 28 ランクでは、成分ごとの大域番号で `ora_numeric` が 15〜21% 速くなり、節点順の番号では変わりませんでした（`log/2026-12-19-numeric-breakdown.log`）。

`bench_ora` は、流体 FEM を模した格子で `ora_symbolic` と `ora_numeric` の時間を測り、`ncomponent` の有無で結果がビット単位で一致することを確かめます。値のビットのハッシュも出すので、ビルドや版の違いで結果が変わらないことも比べられます。6 番目の引数に `component` を渡すと、大域番号を成分ごとに付けます（既定は節点順）。Laurel では `sbatch test/bench.slurm.sh` で投入し、環境変数 `ORA_BENCH_ARGS` で引数を、`ORA_CMAKE_ARGS` で CMake の追加オプションを渡せます（`test/test.slurm.sh` も `ORA_CMAKE_ARGS` を受け取ります）。

利用側では `find_package(ora-f CONFIG REQUIRED)` で探し、`ora-f::ora-f` にリンクします。コンパイラ（`.mod` の形式）と MPI は、ライブラリのビルド時と互換なものを使ってください。

Laurel では、リポジトリのルートからテストジョブを投入します。Intel の Debug と Release でテストし、インストールしたパッケージを `find_package` で使う別プロジェクトからも 4 ランクのテストを実行します。結果は `$LARGEDIR/ora-f/<ジョブ ID>` に出ます。ほかの利用者は、スクリプト冒頭の `#SBATCH -p`（グループ固有のキュー）と `-o`/`-e`（絶対パス）を書き換えてください。

```sh
mkdir -p "$LARGEDIR/ora-f"
sbatch test/test.slurm.sh
```

ORA を内蔵した従来の MPM コード（`MPM_F_solidWater`）とのビット一致も確認する場合は、環境変数 `MPM_SOURCE` にそのソースの絶対パスを設定してから投入します。ppOpen-SOL と METIS の場所は、環境変数 `ppohsol_DIR`、`METIS_ROOT`、`METIS_GKLIB_LIBRARY` で変更できます。既定値は `test/test.slurm.sh` を参照してください。
