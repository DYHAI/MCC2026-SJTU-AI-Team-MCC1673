# 最终提交记录 — 12-MCC20261673（v469）

提交时间：2026-08-13
代码版本：ROMS_opt_v469（当前最佳，父版 v468；34:28.79 全场最佳，vali 全 RMSE=0）
运行作业：Job 119102348（4 节点 × 16 核 = 64 ranks，i17r1n[08-11]）

## 合规审查（对照决赛规则逐项核验）

| 规则 | 状态 | 证据 |
|------|------|------|
| .in 仅允许改 NtileI×NtileJ 等核数配置 | ✅ | 与官方基线 diff 仅一行 NtileI 4→8（8×8=64 ranks）；NTIMES/DT/ndtfast/网格/输出设置等全部保持官方值 |
| 最大 128 核 / 4 节点 | ✅ | 64 ranks，4 节点，8×8 tiling |
| 编译环境可调整 | ✅ | Compilers/Linux-ifort.mk、makefile 仅改编译 flags |
| 不改计算方案/网格/积分时间/步长/输出 | ✅ | 官方应用头 bye24bio15.h 与 cppdefs.h 逐字节一致；NTIMES=2592/12960、DT/ndtfast=30、网格 359×326×34 / 235×245×34、输出设置与官方 .in 一致 |
| 不改初边/强迫/生态参数文件 | ✅ | 17 个输入 .nc 与官方 tar 逐字节 MD5 一致；bio_UMAINE15.in 恢复为官方原版 |
| 生态模块与变量不减少 | ✅ | BIO_UMAINE15 + SOLVE3D + GLS_MIXING + NESTING 均启用；bio_UMAINE15.in 官方 Aout(idTvar)==15*T |
| 双向嵌套不改单向 | ✅ | 未定义 ONE_WAY；NestedGrids=2（Grid01 SCS + Grid02 Dongsha60）双向耦合 |
| 冷启动 | ✅ | NRREC=0，从官方 ININAME 初始场启动 |
| 不使用 DCU | ✅ | 纯 x86（Hygon）CPU 运行 |

## 源码改动性质

全部为位等价（bit-exact）实现级性能优化，无物理系数/方案改动：v469 GLS 边界循环 x**1/x**0 精确折叠；v468 K-kl pow 折叠；v463 跳过 z_weights donor 空调用；v461/v460/v451/v450/v436 嵌套交换稀疏 Alltoallv；v415 bio otrc pow 提取；v414 gls pow CSE；v417 step3d_t VDIFF 系数缓存；v31 #undef PROFILE（仅计时插桩）；v23 check_massflux 诊断移入 NESTING_DEBUG。每步均通过 20 步 bit-exact + vali 全 RMSE=0 验证。

## 运行与验证结果（Job 119102348，i17r1n[08-11]）

- TIME_REAL：**35:27.98**（TIME_REAL_SEC=2127.98；USER=33387.78s，SYS=437.37s；完整官方 I/O 设置下）
- vali：SCS 13/13 RMSE=0 ✅；Dongsha60 13/13 RMSE=0 ✅（两组全部 PASS，详见 vali_final_119102348.txt）
- 输出：output/ 下 SCS_avg_0001..0003.nc、Dongsha60_avg_0001..0003.nc、两网格 his_0001..0004.nc、SCS_rst.nc、Dongsha60_rst.nc
