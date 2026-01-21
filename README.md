# MATLAB室内定位仿真

本示例展示如何在 MATLAB 中搭建一个室内定位仿真流程，包括：

- 设置室内地图、墙体与 AP（无线接入点）参数
- 生成 RSSI 与 IMU 数据
- 使用 EKF 融合，提高定位精度

## 运行方式

在 MATLAB 中进入仓库目录后运行：

```matlab
indoor_positioning_sim
```

如果需要构建 20x15x4m 空间内的 RSSI 指纹数据库，可运行：

```matlab
rssi_fingerprint_raytracing
```

脚本将输出三种定位方式的 RMSE，并绘制轨迹对比图。

## 参数说明

- `mapSize`：室内地图尺寸（米）
- `apPositions`：AP 位置
- `walls`：墙体线段，参与 RSSI 穿墙衰减
- `pathLoss`：RSSI 对距离的衰减模型参数（含 `wallLoss` 穿墙损耗）
- `rssiNoiseStd`、`imuNoiseStd`：测量噪声标准差
- `anchorCount`、`roomSize`：指纹数据库脚本中的锚点数量与空间尺寸
- `shadowingStd`、`rssiNoiseStd`：对数正态阴影与高斯测量噪声强度

你可以根据自己的场景修改参数，或者替换为真实地图与数据。
