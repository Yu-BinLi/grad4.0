# grad4.0

周期边界条件下的二维张量网络蒙卡计算。程序支持 J1–J2 模型的能量测量、梯度优化、随机重构（SR）和自旋关联测量。

## 代码入口

| 文件 | 用途 |
| --- | --- |
| `main.f90`、`run_config.f90`、`datas.f90` | 选择算法、读取参数、设置格点数与张量维数 |
| `sampling.f90`、`mc_numerics.f90` | 蒙卡抽样、分块误差、自相关和有效样本数 |
| `core.f90`、`energy_compute.f90`、`grad_op_mc.f90` | 张量收缩、局域能量、导数及梯度优化 |
| `stochastic_reconf.f90`、`sr_solver.f90` | 采样、构造 SR 方程、求解、检查残差、更新张量 |
| `optimizer_timing.f90` | 分阶段计时、进度和 MPI 负载统计 |
| `tools/replay_correlations.f90`、`tools/reduce_correlations.py` | 从保存的构型重放并汇总自旋关联 |
| `tools/fit_correlations.py` | 双对数幂律拟合和按链重采样 |

`main` 包含可选的分布式样本空间 PCG。默认 `PBC_SR_DISTRIBUTED=false`。要复现加入该选项之前的生产源码，可检出 [88424d7](https://github.com/Yu-BinLi/grad4.0/tree/88424d75b073e339614abed7abf607c540ec414c)。该提交的根目录 Fortran 文件保留生产版本原文。

## 编译

依赖 GNU Fortran、MPI、GNU Make、BLAS/LAPACK、TNSP 3.1 和 Python 3。Python 后处理使用 NumPy、SciPy 和 Matplotlib。请使用与编译器及 MPI 匹配的 TNSP 库和 Fortran 模块。仓库不包含第三方库、初始张量、检查点或计算结果。

**物理边长为 `BASE * 2**(L-1)`。** `make L=` 指收缩层数，`D` 和 `DC` 也是编译期参数。为不同尺寸或编译选项指定独立的 `BUILD` 目录。

| 物理边长 | 4 | 6 | 8 | 12 | 16 | 24 | 32 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `L` | 2 | 2 | 3 | 3 | 4 | 4 | 5 |
| `BASE` | 2 | 3 | 2 | 3 | 2 | 3 | 2 |

在集群上请通过作业调度器分配计算节点，再编译和运行。以下命令用于 PBS 作业内部，以物理 4×4、D=2、Dc=16 回归测试为例。预先设置 `TNSP_DIR`，指向含有 `libTensor-3.1.a` 和 `*.mod` 的绝对路径。设置 `PBC_INPUT` 为匹配测试尺寸的张量文件绝对路径。

```bash
set -eu
cd "$PBS_O_WORKDIR"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
build="$PWD/build/qa4"
make -j4 FC=mpif90 L=2 BASE=2 D=2 DC=16 BUILD="$build" \
  TNSP_DIR="$TNSP_DIR" BLAS_BACKEND=mkl-sequential \
  FFLAGS='-O2 -ffree-line-length-none -fallow-argument-mismatch -DPBC_DISABLE_SQUARE -DPBC_GRAD4_TILE=2 -DPBC_GRAD4_BC -fcheck=bounds' \
  all test input-test chain-test distributed-test correlations

for n in 1 2 4; do
  for t in test_mc_numerics test_sr_solver test_sr_distributed test_input_state test_chain_reuse test_small_system; do
    dir="$build/qa-$PBS_JOBID-$t-$n"
    mkdir "$dir"
    (cd "$dir" && mpirun -n "$n" "$build/$t")
  done
done
```

`make test` 构建测试程序，运行由上面的循环完成。没有 MKL 时可选择 `BLAS_BACKEND=system`，并确保系统 BLAS/LAPACK 包含所需例程。Makefile 默认读取 `~/make.inc`，可设置 `CONFIG_MK=/dev/null` 禁用。使用大尺寸编译时去掉调试用的 `-fcheck=bounds`。

生产用的薄矩阵分解来自 `tools/build_thin.py`。在 PBS 计算节点上，将 `TNSP_TDATA` 设为原始 TNSP 3.1 的 `TData.f90` 路径，将 `TNSP_INSTALLED` 设为已安装库的目录，运行 `python3 tools/build_thin.py thin "$PWD/build/thin"`。输出目录须尚未存在。随后将 `TNSP_DIR` 指向该新目录。生成过程只修改副本。

## 运行和续算

从匹配维数的 cluster-update 张量或已保存的优化态开始。若初态是 2×2 单胞的 `conv.dat`，可用 `tools/prepare_cluster_input.py --source FILE --D D --size N --output FILE` 铺成目标格点。已有完整格点张量可直接指定 `--input`。每次启动使用新的输出目录。

以下为同一个 PBS 作业内的 Open MPI 示例。输入和上面的构建相匹配。样本数按每个进程计，实际总数为进程数乘以 `--samples`。

```bash
ranks=$(wc -l < "$PBS_NODEFILE")
samples=$(( (10000 + ranks - 1) / ranks ))
export PBC_J2=0.5 PBC_THERMAL_SWEEPS=30 PBC_RHO=true PBC_STEP_TIMING=true
export PBC_SR_ENERGY=total PBC_SR_STEP=0.1 PBC_SR_SHIFT=0.001
export PBC_SR_SOLVER=sample PBC_SR_MAXITER=1000 PBC_SR_FALLBACK_MAXITER=4000
export PBC_SR_RTOL=1e-8 PBC_SR_ATOL=1e-12 PBC_SR_DISTRIBUTED=false
export PBC_COMPACT_SR=true PBC_PACKED_BCAST=true PBC_SR_KEEP_PLAQUETTES=true
export PBC_SAVE_CHAIN=true
python3 tools/run.py --exe "$build/pbc_opt" --method sr --input "$PBC_INPUT" \
  --ranks "$ranks" --hostfile "$PBS_NODEFILE" --steps 1 --samples "$samples" \
  --seed 1729 --out "$PWD/results/sr-$PBS_JOBID"
```

- `--method` 可选 `sr`、`gradient`、`energy`。直接调用可执行文件时用 `PBC_METHOD`、`PBC_STEPS`、`PBC_SAMPLES`、`PBC_INPUT` 和 `PBC_SEED`。
- `PBC_SR_ENERGY=total` 时步长 α 按总能量梯度定义。上面的 0.1 为显式选取的示例。输出 `SR_E.dat` 给出每格点能量和分块标准误。真残差和状态码位于 `SR_diagnostics.dat`。
- 同一作业内更新张量时复用上一条链的末构型。使用 `Tensor_SRk.dat` 在新作业中续算时会重新热化，局部态编号从 0 开始。若上段在全局第 k 态停止，新段第 j 态对应全局第 k+j 态。张量可能先于该态能量写完。
- `PBC_SR_DISTRIBUTED=true` 会按参数分片重排导数，再按样本归约。额外内存和跨节点重排可能抵消求解加速。请在目标节点和样本规模上校验时间与原方程残差后再启用。

## 自旋关联与幂律

`PBC_SAVE_CHAIN=true` 保存本段**初始态**的 `state0_chain_*.dat`。重放时使用同一初态、编译尺寸、D、Dc 和耦合常数。重放程序针对 J2/J1=0.5。在新目录中设置 `PBC_INPUT` 和 `CORR_INPUT`（构型目录），并指定起始链编号 `CORR_FIRST`、链数 `CORR_CHAINS` 和每链样本数 `CORR_SAMPLES`。链数必须是重放进程数的正整数倍。

以下示例假设已编译物理 24×24 版本，且有 392 条链，每链 26 个样本。令 `root` 指向仓库绝对路径，`build` 指向对应编译目录。请在已分配至少 28 个进程的计算节点上运行。

```bash
export CORR_FIRST=0 CORR_CHAINS=392 CORR_SAMPLES=26
mpirun -n 28 "$build/replay_correlations"
python3 "$root/tools/reduce_correlations.py" 24 26 0 392 .
python3 "$root/tools/fit_correlations.py" chain_means.npy --out full --plot
python3 "$root/tools/fit_correlations.py" chain_means.npy --rmax 9 --out r2-9 --plot
```

先对各格点的有符号自旋点积做蒙卡平均，再做空间平均。拟合使用平均结果的绝对值，按 `log |C(r)| = log A − η log r` 做等权最小二乘。整条链作为 bootstrap 重采样单位，保留不同距离间的相关性。默认范围为 2 至物理边长的一半。输出包括拟合参数、各点误差、拟合值和可选的双对数图。
