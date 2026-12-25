# Docker 构建与使用指南

本目录说明如何使用 `docker/` 下的 Dockerfile 构建并运行 SpaMFC 镜像。所有构建命令都应在**仓库根目录**执行，因为构建上下文需要包含 `environment.yml`、`SpaMFC/` 等文件。

## 镜像一览

| Dockerfile | 基础镜像 | 预装内容 | 工作目录 | 适用场景 |
|------------|----------|----------|----------|----------|
| `docker/Dockerfile.cpu` | `mambaorg/micromamba:debian12-slim` | SpaMFC + PyTorch CPU 2.2 + DGL 1.1 + scNiche | `/app` | 无 GPU 的服务器 / 本地 |
| `docker/Dockerfile.base` | `mambaorg/micromamba:debian12-slim` | SpaMFC（复制整个仓库） | `/workspace` | 开发调试、自定义依赖 |
| `docker/Dockerfile.cuda12.4` | `nvidia/cuda:12.4.1-devel-ubuntu22.04` | SpaMFC + PyTorch 2.2 (cu121) + DGL 1.1 + scNiche | `/app` | 需要 GPU 或生态位（niche）分析 |
| `docker/Dockerfile` | 同 `Dockerfile.cuda12.4` | 同上 | `/app` | 默认 CUDA 镜像 |

> 所有镜像均使用清华镜像源（conda-forge / bioconda / PyPI），如在海外网络环境请修改各 Dockerfile 中的 `.condarc` 与 `/etc/pip.conf`。

## 构建

```bash
# CPU 镜像
docker build -f docker/Dockerfile.cpu -t spamfc:cpu .

# 开发镜像（包含 examples、configs、tests）
docker build -f docker/Dockerfile.base -t spamfc:base .

# GPU 镜像（需要 Docker 19.03+ 与 NVIDIA Container Toolkit）
docker build -f docker/Dockerfile.cuda12.4 -t spamfc:cuda12.4 .
```

## 运行

`Dockerfile.cpu` 与 CUDA 镜像只把 `SpaMFC/`、`setup.py`、`README.md` 复制进 `/app`，**不包含 `examples/`**。运行时把仓库（或数据目录）挂载到容器内即可：

```bash
# CPU 镜像：运行内置示例数据上的 CAF 分析
docker run --rm -v "$PWD:/workspace" -w /workspace spamfc:cpu \
    SpaMFC run --input examples/adata_downsample.h5ad \
    --celltype-col anno_cell2location --sample-col orig.ident \
    --celltype "CAF" --features spatial,expression \
    --output ./results/cafs

# CPU 镜像：进入交互式 shell
docker run --rm -it -v "$PWD:/workspace" -w /workspace spamfc:cpu bash

# GPU 镜像：使用全部 GPU 进入交互式 shell
docker run --gpus all --rm -it -v "$PWD:/workspace" -w /workspace spamfc:cuda12.4

# 开发镜像：仓库已复制到 /workspace，直接运行
docker run --rm -it spamfc:base
```

> 在容器内以挂载目录为工作目录时，输出目录（如 `./results/`）会写回宿主机当前目录，请确保有写权限。

## 镜像内包含的可选依赖

- `gseapy`、`infercnvpy`、`openpyxl`：由 `environment.yml` 安装，功能富集、CNV 推断与 Excel 报告可直接使用。
- `scNiche`：依赖 PyTorch 与 DGL，Dockerfile 中在安装完 torch / dgl 之后单独 `pip install`。
- `tests/` 与 `examples/` 仅在 `Dockerfile.base` 中通过 `COPY . .` 进入镜像。

## 常见问题

1. **`chown: cannot access '/app'`**：旧版 Dockerfile 在 `/app` 不存在时执行 `chown`，1.0.0 已修复（先 `mkdir -p /app`）。
2. **构建时下载超时**：可调大 `MAMBA_DOWNLOAD_RETRIES` / `MAMBA_REMOTE_FETCH_TIMEOUT_SECS`（Dockerfile 顶部环境变量），或替换镜像源。
3. **GPU 镜像 `--gpus all` 报错**：请先安装 NVIDIA Container Toolkit 并确认 `nvidia-smi` 在宿主机可用。
4. **只改代码不想重新构建镜像**：使用 `docker/Dockerfile.base` 并在运行时 `-v "$PWD:/workspace"` 挂载仓库；或直接 `pip install -e .` 的本地环境。
