## 1. 介绍

finite difference for magnetotelluric 2D forward modeling

大地电磁二维有限差分法正演

## 2. 说明

二维大地电磁正演的程序已经很多了，不过基本都是用C++或者Fortran写的，而且主要用的是有限元方法（FEM）。

这里用有限差分实现二维正演，理论更为直观简单，同时python便于绘图。

## 3. 安装与测试

```bash
pip install -r requirements.txt
python -m unittest discover -s tests -v
```

测试包含均匀半空间和三层模型的 TE/TM 解析解回归，可用于检查边界条件、相位约定和线性求解器兼容性。直接运行主程序仍可使用：

```bash
python MT2D.py
```

## 4. AI 扫描与修复声明

本仓库的一轮代码审查由 AI 辅助扫描完成。以下问题系 AI 扫描发现，并在本轮提交中修复或补充了自动化测试：

- TM 模式的左右和底部边界误用了 TE 模式的 1D 电场解，现已改为使用 1D TM 磁场解；
- SciPy 新版本移除了 `bicgstab` 的 `tol` 参数，现已增加 `rtol`/`tol` 兼容处理；
- NumPy 新版本移除了 `np.complex`，现已改用 Python 内置 `complex`；
- 迭代求解器返回值原先未检查，现已在未收敛或出现非有限值时抛出异常；
- 原 notebooks 主要是可视化检查，现新增 `tests/test_mt2d.py` 对半空间和层状模型进行数值回归。

TM 相位按当前程序的场量约定返回时会与 TE 相差约 180°，notebook 中的 `phsyx - 180` 是显示时的归一化处理；测试中对应使用 `analytic_phase + 180` 进行比较。



