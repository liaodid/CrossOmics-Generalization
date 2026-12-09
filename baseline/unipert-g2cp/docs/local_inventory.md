# UniPert-G2CP 本地文件盘点

盘点日期：2026-10-22。

## 文件性质

当前目录是上游复现代码与分析 notebook 的代码仓库，不是完整的可直接运行模型发布包：

- `UniPert/`：30 个 Python 文件和 5 个 shell 脚本，包含 UniPert 表征模型、数据集、损失、训练/评估入口及实验脚本。
- `G2CP/`：16 个 Python 文件和 5 个 shell 脚本，包含改造后的 GEARS 骨干、G2CP 训练入口、推理和 LINCS 批处理脚本。
- `analysis_assets/`：22 个 Jupyter notebook，用于论文图表和结果分析；运行 notebook 不等于重新训练模型。
- `docs/`、`README.md`、`LICENSE`、`extra/`：来源、复现说明、许可证和额外源码登记。

总计为 46 个 `.py`、22 个 `.ipynb`、10 个 `.sh`，没有发现数据表、AnnData、模型 checkpoint 或其他大体积二进制资源。

## 预训练权重状态

本地没有预训练权重。以下上游约定的目录当前都不存在或为空：

- `UniPert/current_model/`
- `UniPert/saved_models/`
- `G2CP/saved_models/`
- `UniPert/data/`、`G2CP/data/`
- `UniPert/results/`、`G2CP/results/`

递归搜索也没有发现 `.pt`、`.pth`、`.ckpt`、`.bin`、`.safetensors`、`.pkl`、`.h5`、`.h5ad`、`.npz` 或 `.npy` 文件。代码中提到的 `current_model`、`saved_models`、数据和结果目录只是上游运行时约定；README 明确说明作者发布的数据、模型权重和中间结果需要从 Zenodo 另行获取。

因此当前仓库可以用于阅读和修改代码，但不能直接加载作者的 UniPert 发布模型，也不能直接运行 G2CP 训练/推理。下载资源后，建议实体文件放到 `data/unipert-g2cp-zenodo/raw/`，再按 `data/unipert-g2cp-zenodo/README.md` 的约定链接或映射到上游期望路径，并记录文件大小和 SHA256。

## 代码分层

- `UniPert/unipert/model.py`、`modules.py`、`dataset.py`：UniPert 的分子/蛋白表示学习和训练接口。
- `G2CP/backbone_model/GEARS/gears/`：GEARS 数据、模型、训练和推理骨干。
- `G2CP/train_G2CP_*.py`：不同训练划分或迁移设置的入口，不能把不同入口的结果混作同一实验。
- `run_scripts/`：批量运行脚本，使用前需修改作者机器的固定路径、环境名、GPU 编号和数据位置。
- `analysis_assets/`：依赖预先生成的数据、权重或结果的分析脚本。

上游提交号记录为 `5939b6b76b2b52209c4563b7850ca6cff7c48ec3`；本地复现说明也明确标注尚未完成环境、数据、权重和单任务验证。
