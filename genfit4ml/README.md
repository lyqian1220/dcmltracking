# Genfit4ML

## 项目简介
Genfit4ML 是一个基于 [Genfit](https://github.com/GenFit/GenFit) 的独立的粒子径迹拟合工具，专为机器学习和高性能计算环境设计。该项目旨在通过结合BESIII几何、磁场和物质效应，提供高精度的粒子径迹拟合和外推等功能。



## 项目结构
```
.
├── CMakeLists.txt          # CMake 配置文件
├── README.md               # 项目说明文档
├── setup.sh                # 环境配置脚本
├── .vscode/                # VSCode 配置文件
├── build/                  # 构建输出目录
├── cmake/                  # CMake 模块
├── data/                   # 数据文件（如测量数据和结果）
├── fieldMap/               # 磁场映射文件
├── geometry/               # 几何描述文件
├── script/                 # 脚本文件
└── src/                    # 源代码
```

---

## 依赖
运行和构建该项目需要以下依赖：
- **C++17 或更高版本**
- **ROOT**（用于几何和材料接口）
- **CMake**（版本 3.10 或更高）
- **Genfit**（Genfit 拟合库）

---

## 构建与运行

### 1. 配置环境
运行 `setup.sh` 脚本以配置环境变量：
```bash
source setup.sh
```

### 2. 构建项目
在项目根目录下运行以下命令：
```bash
mkdir -p build
cd build
cmake ..
make
```

### 3. 运行程序
构建完成后，运行 `FitTrack` 或 `FitTrack4ML` 可执行文件：
```bash
./build/FitTrack
```
或
````
./script/run_fitTrack4ML.sh
````


---

## 数据文件说明
- **`data/`** 目录包含输入和输出数据文件：
  - `p11_hits_2.csv`：模型预测MDC测量击中数据
  - `p11_results_1.csv`：模型预测Track参数
- **`fieldMap/`** 目录包含磁场映射文件：
  - `2008-04-03BESIII-field-Mode4.dat`：BESIII 磁场数据
- **`geometry/`** 目录包含几何描述文件：
  - `Bes3MdcGeom_200720.root`：BESIII MDC 几何文件
  - `BESIII_MDC_wire_position.txt`：MDC 信号丝位置文件

---

## 主要功能
- **Track拟合**：使用 Kalman 滤波器进行Track拟合。
- **几何与磁场支持**：支持复杂几何和磁场建模。
- **材料效应处理**：通过 `TGeoMaterialInterface` 模拟材料效应。

---

## 代码结构
- **`src/FitTrack.cpp`**：主程序，负责Track拟合的流程控制。
- **`src/GenfitField.cpp`**：磁场管理模块。
- **`src/Genfit4MLUtil.cpp`**：工具函数集合。

---

## 常见问题
1. **如何更改输入数据文件？**
   修改 `src/FitTrack.cpp` 中的以下代码：
   ```cpp
   std::string hitListFile = (projectDir / "data/p11_hits_2.csv").string();
   std::string trackListFile = (projectDir / "data/p11_results_1.csv").string();
   ```

2. **如何启用调试模式？**
   将 `debug` 变量设置为 `true`：
   ```cpp
   bool debug = true;
   ```


---



## 许可证
本项目基于 [MIT License](LICENSE) 开源。

---