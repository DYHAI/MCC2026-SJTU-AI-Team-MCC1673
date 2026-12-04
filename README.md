# 12-MCC20261673 — MCC2026 决赛 ROMS_CoSiNE（v469）

> 🏆 **MCC2026 星锐奖（优胜奖）**
>
> 🏆 **MCC2026 全国决赛第 9 名（共 24 队）**

队伍：**12-MCC20261673**（抽签序号 12，队伍编号 MCC20261673）
代码版本：**ROMS_opt_v469**（父版 v468）
正式成绩：**35:27.98**（Job 119102348），vali 全部 RMSE=0 ✅

---

## 获奖情况

### MCC2026 星锐奖（优胜奖）

本队（**AI-Team / MCC20261673**）获得 2026 海洋计算挑战赛
（Marine Computing Challenge）**星锐奖（优胜奖）**。

<p align="center">
  <img src="images/star-excellence-award.png" width="72%" alt="MCC2026 星锐奖（优胜奖）证书" />
</p>

### 全国决赛成绩

本次 **MCC2026 全国决赛** 共 24 支队伍，本队（**12-MCC20261673 / MCC1673**）最终获得 **第 9 名**。

<p align="center">
  <img src="images/final-ranking-9-of-24.jpg" width="72%" alt="全国决赛排名（9/24）" />
</p>

<p align="center">
  <img src="images/final-certificate.jpg" width="42%" alt="获奖证书" />
</p>

---

## 一、代码介绍

本目录是 ROMS（Regional Ocean Modeling System）区域海洋模式，耦合 **CoSiNE15** 生态模型，对南海（SCS）与东沙 60km（Dongsha60）进行**双向嵌套**的完整 3 天真实场模拟。

### 关键配置

| 项目 | 配置 |
|------|------|
| 求解器 | SOLVE3D 三维原始方程 + GLS_MIXING 湍流闭合 |
| 生态模块 | BIO_UMAINE15（15 个生态状态变量，全部保留） |
| 嵌套 | NESTING 双向耦合（未定义 ONE_WAY），NestedGrids=2 |
| 启动方式 | 冷启动 NRREC=0，读取官方初始场 |
| Grid01 SCS | 359×326×34，DT=100 s |
| Grid02 Dongsha60 | 235×245×34，DT=20 s |
| ndtfast | 30 |
| 积分时长 | NTIMES = 2592 / 12960（完整 3 天） |

### 优化性质

在官方 ROMS_CoSiNE15 基础上只做**位等价（bit-exact）的实现级性能优化**，未改动任何物理方案、系数、网格、积分时间、时间步长或输出设置：

- v469 GLS 边界循环 x**1 / x**0 精确折叠（本版）
- v468 K-kl pow 折叠
- v463 跳过 z_weights donor 死代码调用
- v461 / v460 / v451 / v450 / v436 嵌套交换稀疏 Alltoallv
- v417 step3d_t VDIFF 三对角系数缓存
- v415 biology otrc pow 提取；v414 gls_corstep pow CSE
- v31 `#undef PROFILE`（去除计时插桩）；v23 check_massflux 诊断移入 NESTING_DEBUG

合规审查逐项证据见 `SUBMISSION_RECORD.md`。

---

## 二、目录结构

| 路径 | 说明 |
|------|------|
| `ROMS/` | CoSiNE15 源码（应用头 `ROMS/Include/bye24bio15.h`） |
| `ROMS/External/ocean_SCS_Dongsha60_bio15.in` | 运行参数（相对官方仅 `NtileI 4→8` 一行） |
| `ROMS/External/bio_UMAINE15.in` | 生态参数（官方原版） |
| `Compilers/Linux-ifort.mk` | ifort 编译配置 |
| `makefile` | 构建脚本（ROMS_APPLICATION=BYE24BIO15） |
| `oceanM` | 预编译可执行（md5 `2369cdfe90c565eaa11106e047ee9a21`） |
| `Inputfiles/SCS`、`Inputfiles/Dongsha60` | 17 个输入数据（初始/边界/强迫/网格/接触） |
| `output/` | 运行输出 |
| `run_full.sh` | 完整 3 天 Slurm 运行脚本 |
| `SUBMISSION_RECORD.md` | 合规审查与成绩记录 |
| `vali_final_119102348.txt` | vali 校验结果 |
| `notes/OPT_LOG.md` | 优化日志 |

---

## 三、运行环境（概要）

详细清单见 `ENVIRONMENT.md`。

- OS：CentOS/RHEL 7 x86_64，内核 3.10.0-957.el7；CPU **Hygon C86 7185 32-core**（纯 CPU，无 DCU/GPU）
- Slurm 分区 `kshcexclu06`；固定节点 **i17r1n[08-11]**（每节点 32 核）
- 编译器：Intel Fortran **2017.5.239**
- 数学库：NetCDF **4.4.1**（intel 版）、HDF5 **1.8.20**（intel 版）
- MPI：HPC-X **2.7.4**（intel-2017.5.239）

---

## 四、编译方法

```bash
module purge
module load mathlib/netcdf/4.4.1/intel \
            mpi/hpcx/2.7.4/intel-2017.5.239 \
            mathlib/hdf5/1.8.20/intel \
            compiler/intel/2017.5.239

cd /public/share/mcc2026_final/final/12-MCC20261673
make          # 生成 oceanM（如需全新构建先执行 make clean）
```

编译配置由 `Compilers/Linux-ifort.mk` 控制：

- `FC = ifort`（USE_MPI/USE_MPIF90 开启后为 `mpif90`）
- `FFLAGS = -fp-model precise -O3 -unroll=0 -qno-opt-dynamic-align -falign-loops=32 -qopt-calloc`
- `CPPFLAGS = -P -traditional -DMPI`
- NetCDF 路径：`/public/software/mathlib/netcdf/4.4.1/intel/{include,lib}`

---

## 五、运行方法

```bash
cd /public/share/mcc2026_final/final/12-MCC20261673
sbatch run_full.sh
```

`run_full.sh` 会完成：

1. 申请 **4 节点 × 16 进程 = 64 ranks**：`-N 4 -n 64 --exclusive --nodelist=i17r1n[08-11] --time=04:00:00`
2. 加载上述模块，设置 `OMP_NUM_THREADS=1`、`ulimit -s unlimited`、`TMPDIR=.tmp`
3. 执行 `mpirun -np 64 ./oceanM ROMS/External/ocean_SCS_Dongsha60_bio15.in`
4. 结束后生成：
   - `time_cmd_final_v469_<jobid>.txt`（TIME_REAL/USER/SYS）
   - `log_opt_final_v469_<jobid>.txt`（完整运行日志）
   - `slurm_final_<jobid>.out`（起止时间与 oceanM 的 md5）

---

## 六、输出与验证

### 输出

`output/` 与官方基准完全同构，共 16 个文件，无减少、无关闭：

- SCS：`SCS_avg_0001..0003.nc`、`SCS_his_0001..0004.nc`、`SCS_rst.nc`
- Dongsha60：`Dongsha60_avg_0001..0003.nc`、`Dongsha60_his_0001..0004.nc`、`Dongsha60_rst.nc`

### vali 验证

```bash
conda activate vali
python /public/home/pengwenlei/DYH_program/SJTU_MCC2026_final/scripts/vali_run.py
# 参考基准：/public/share/mcc2026_final/output/
```

判定标准：SCS 与 Dongsha60 两组全部变量 RMSE=0 为 PASS。

---

## 七、成绩记录

全国决赛：**第 9 名 / 24 队**（详见上文「全国决赛成绩」）

| 项目 | 数值 |
|------|------|
| 正式提交作业 | Job 119102348（i17r1n[08-11]，64 ranks） |
| TIME_REAL | **35:27.98**（TIME_REAL_SEC=2127.98；USER=33387.78 s，SYS=437.37 s） |
| vali | SCS 13/13 RMSE=0 ✅；Dongsha60 13/13 RMSE=0 ✅ |

> 注：内部优化 I/O 配置下最佳为 34:28.79（Job 119097954）；正式提交恢复官方完整 I/O 设置后为 35:27.98，以上表为准。
