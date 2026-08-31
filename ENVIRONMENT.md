# 运行环境信息 — 12-MCC20261673

## 一、硬件与操作系统

| 项目 | 信息 |
|------|------|
| OS | CentOS/RHEL 7，内核 `3.10.0-957.el7.x86_64` |
| 架构 | x86_64（纯 CPU 运行，无 DCU/GPU） |
| CPU | Hygon C86 7185 32-core Processor（32 核/节点） |
| 运行节点 | `i17r1n[08-11]`，共 4 节点 |

## 二、Slurm 调度

| 项目 | 配置 |
|------|------|
| 分区 | `kshcexclu06` |
| 申请规格 | `-N 4 -n 64 --exclusive --nodelist=i17r1n[08-11]` |
| 时限 | `--time=04:00:00` |
| 并行方式 | 64 个 MPI rank（每节点 16），每 rank 1 个 OpenMP 线程 |

满足决赛规则：4 节点上限、128 核上限（实际使用 64 核）。

## 三、软件模块

`run_full.sh` 中加载的模块（`module purge` 后）：

| 模块 | 版本 | 说明 |
|------|------|------|
| `compiler/intel/2017.5.239` | 2017.5.239 | Intel Fortran（ifort） |
| `mpi/hpcx/2.7.4/intel-2017.5.239` | HPC-X v2.7.4 | MPI（基于 OpenMPI），bin 目录 `/opt/hpc/software/mpi/hpcx/v2.7.4/intel-2017.5.239/bin` |
| `mathlib/netcdf/4.4.1/intel` | 4.4.1 | NetCDF C/Fortran，路径 `/public/software/mathlib/netcdf/4.4.1/intel/{include,lib}` |
| `mathlib/hdf5/1.8.20/intel` | 1.8.20 | HDF5 |

## 四、编译配置

文件：`Compilers/Linux-ifort.mk`、`makefile`

| 项目 | 值 |
|------|-----|
| FORT / FC | `ifort`（启用 MPI 后为 `mpif90`） |
| ROMS_APPLICATION | `BYE24BIO15` |
| USE_MPI / USE_MPIF90 | `on` |
| USE_NETCDF4 | 未启用（走 `netcdf/4.4.1/intel` 路径） |
| FFLAGS | `-fp-model precise -O3 -unroll=0 -qno-opt-dynamic-align -falign-loops=32 -qopt-calloc` |
| CPPFLAGS | `-P -traditional -DMPI` |
| NETCDF_INCDIR | `/public/software/mathlib/netcdf/4.4.1/intel/include` |
| NETCDF_LIBDIR | `/public/software/mathlib/netcdf/4.4.1/intel/lib` |

说明：`-unroll=0`、`-qno-opt-dynamic-align`、`-falign-loops=32`、`-qopt-calloc` 均为在 v217/v469 验证过的实测最快编译选项；`-fp-model precise` 保证与官方参考结果 bit-exact。

## 五、运行时环境变量与设置

在 `run_full.sh` 中设置：

```bash
export LANG=C LC_ALL=C
export TMPDIR="$ROOT/.tmp" TEMP="$TMPDIR" TMP="$TMPDIR"
export OMP_NUM_THREADS=1
ulimit -s unlimited
ulimit -l unlimited
```

- `OMP_NUM_THREADS=1`：纯 MPI 并行，每 rank 单线程
- `ulimit -s unlimited`：配合去掉 `-heap-arrays` 后的栈临时数组
- `TMPDIR`：指向本目录 `.tmp/`，避免占用系统 /tmp

## 六、预编译可执行

| 项目 | 值 |
|------|-----|
| 文件 | `oceanM` |
| md5 | `2369cdfe90c565eaa11106e047ee9a21` |
| 编译时间 | 2026-08-13 12:48 |

## 七、相关记录文件

- `time_cmd_final_v469_119102348.txt`：TIME_REAL/USER/SYS
- `log_opt_final_v469_119102348.txt`：完整运行日志
- `slurm_final_119102348.out`：作业起止时间与 oceanM md5
- `vali_final_119102348.txt`：vali 校验结果（全部 RMSE=0）
- `SUBMISSION_RECORD.md`：合规审查与成绩记录
