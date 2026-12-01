# ora-f

ORA（owned-row assembly）は、PETSc の `MatConvert(MATIS → MPIAIJ)` に相当する Fortran/MPI ライブラリです。各ランクが自ランクの要素だけから作った局所 CRS を受け取り、大域行ごとに所有ランクへ集めて加算します。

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
- `peers`: `comm` 内の隣接ランク（0 始まり）。
- `halo_ptr`, `halo_lid`: 隣接ランクごとの共有自由度（1 始まり）。ランク対の両側で同じ自由度を同じ順に並べる。3 ランク以上で共有する自由度は、全共有相手を互いに登録する。隣接ランクがなければ `peers` と `halo_lid` は長さ 0、`halo_ptr=[1]`。共有自由度が 0 個の隣接ランクがあってもよい。
- `comm`: イントラコミュニケータ。`use mpi` の整数ハンドルで渡す（`mpi_f08` なら `comm%MPI_VAL`）。

## 省略可能な引数（`ora_symbolic`）

- `owned`: 局所行ごとの所有フラグ。各自由度の所有ランクは 1 つ。指定するなら全ランクで渡す。`owned` と `split_shared` をともに省略した場合は、その自由度を共有するランクのうち最小のランクが所有する。
- `split_shared`: 共有境界を節点単位で二分するとき、節点あたりの成分数を全ランクで指定する。スカラーなら `split_shared=1`。複数成分では局所自由度を成分ごとに並べ、各ハロー区間にも同じ節点列を成分ごとに繰り返す。2 ランクだけで共有する節点のうち、ハロー順の前半（端数切り捨て）を小さいランク、残りを大きいランクが所有する。3 ランク以上で共有する節点は最小ランクが所有する。`owned` と同時には指定できない。
- `owned_order`: 所有行の局所番号を、採番したい順に各 1 回ずつ並べる。省略時は局所番号順。
- `force_rebuild`: `.true.` で再構築する。2 回目以降の呼び出しは、これを指定しないと何もせずに戻る。CRS 構造、ハロー、所有関係、`split_shared`、`owned_order`、`comm` を変えたら全ランクで指定する。構造変更は自動検出しない。
- `dedup`: 所有行の列を重複なしにまとめる方法。`ora_dedup_hash`（既定）はハッシュ表、`ora_dedup_sort` は全候補のソートと二分探索を使う。定数は `use ora` から取り込む。どちらの方法でも、結果の CRS、値、加算順序は同じ。

## 結果

- `plan%row_ptr`, `plan%col_ind`, `plan%val`: 所有行の CRS。`col_ind` は大域番号で、行内で昇順。`val` は `ora_numeric` が埋める。自ランクの寄与を先に、続いて隣接ランクからの寄与を `peers` の順に加算する。
- 大域番号は 1 始まりで、ランク順に振る。所有行範囲は `plan%row_start:plan%row_end`（`plan%offset = row_start-1`）。所有行がなければ `row_start=row_end+1`。
- `plan%local_to_global(i)`: 局所自由度 `i` の大域番号。所有行範囲内なら、`local_to_global(i)-offset` が所有行だけを持つ局所ベクトルでの添字になる。右辺の加算と、解を共有自由度へ配る処理は呼び出し側で行う。
- `offset`, `row_start`, `row_end`, `local_to_global`, `col_ind` は `integer(int64)`。`plan%row_ptr` などの局所添字はデフォルト整数で、局所の非ゼロ数や隣接ランクごとの送受信要素数がその範囲を超えると `MPI_Abort` する。

## 使用上の注意

- 初回と再構築の `ora_symbolic` は集団通信を含む。`ora_numeric` も含め、全ランクで同じ順に呼ぶ。複数のプランが同じコミュニケータを使ってもよいが、その場合もプランをまたいだ呼び出し順を全ランクでそろえる。スレッドから並行して呼ぶ場合は、プランごとに別のコミュニケータを使う。
- 呼び出し側は MPI コミュニケータを有効に保つ。ORA の呼び出し中、同じコミュニケータでタグ 10、11、20 または `MPI_ANY_TAG` の受信を待たせておかない。
- 入力の不整合を検出すると `MPI_Abort` する。`MPI_Abort` できない場合（`ora_symbolic` より前の `ora_numeric` 呼び出しなど）は `error stop` する。

## ビルドと検証

CMake 3.24 以降と MPI 対応 Fortran コンパイラを使います。テストは 4 ランクで実行します。

```sh
cmake --preset gnu-release
cmake --build --preset gnu-release
ctest --preset gnu-release
cmake --install build/gnu-release --prefix /path/to/install/ora-f
```

プリセットはほかに `gnu-debug`、`intel-llvm-release`、`intel-llvm-debug` があります。コンパイラやインストール先のパスは、`misc/CMakeUserPresets.json.template` をリポジトリのルートに `CMakeUserPresets.json` としてコピーして設定できます。テンプレートには configure プリセットしかないので、ビルドとテストは `cmake --build build/local-intel`、`ctest --test-dir build/local-intel` で行います。

利用側では `find_package(ora-f CONFIG REQUIRED)` で探し、`ora-f::ora-f` にリンクします。コンパイラ（`.mod` の形式）と MPI は、ライブラリのビルド時と互換なものを使ってください。

Laurel では、リポジトリのルートからテストジョブを投入します。Intel の Debug と Release でテストし、インストールしたパッケージを `find_package` で使う別プロジェクトからも 4 ランクのテストを実行します。結果は `$LARGEDIR/ora-f/<ジョブ ID>` に出ます。ほかの利用者は、スクリプト冒頭の `#SBATCH -p`（グループ固有のキュー）と `-o`/`-e`（絶対パス）を書き換えてください。

```sh
mkdir -p "$LARGEDIR/ora-f"
sbatch test/test.slurm.sh
```

ORA を内蔵した従来の MPM コード（`MPM_F_solidWater`）とのビット一致も確認する場合は、環境変数 `MPM_SOURCE` にそのソースの絶対パスを設定してから投入します。ppOpen-SOL と METIS の場所は、環境変数 `ppohsol_DIR`、`METIS_ROOT`、`METIS_GKLIB_LIBRARY` で変更できます。既定値は `test/test.slurm.sh` を参照してください。
