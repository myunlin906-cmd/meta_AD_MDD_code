# 公开代码版使用与上传

这是一套独立的代码展示包。完整的 `meta_AD_MDD` 仓库继续保持 Private。

## 本地检查和演示

在这个目录打开 PowerShell：

```powershell
python scripts/validate_public_preview.py
python -m pip install -r 03_Imaging_Transcriptomics/01_code/requirements.txt
python scripts/run_demo.py
```

示例只使用合成数据，输出在 `03_Imaging_Transcriptomics/demo_outputs/`，不会被上传脚本打包。若仅检查上传环境，执行：

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\scripts\publish_code_preview.ps1 -CheckOnly
```

## 新建一个独立仓库

在 GitHub 创建名为 `meta_AD_MDD_code` 的新仓库。仓库保持为空：不要勾选自动添加 README，不添加 .gitignore，也不在创建时代选许可证。需要公开展示时，可将这个新的代码仓库设为 Public。

此操作不涉及将现有完整仓库改为 Public。新仓库使用全新历史；不要从完整仓库复制 `.git`。

## 上传代码展示版

新建空仓库后执行：

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\scripts\publish_code_preview.ps1
```

默认目标是 `https://github.com/myunlin906-cmd/meta_AD_MDD_code.git`。脚本只导出白名单文件，创建全新提交后上传。它会拒绝名为 `meta_AD_MDD` 的完整仓库，也会拒绝已有提交的目标仓库；不会覆盖远程历史。

上传成功后检查新仓库只有代码、模板、格式说明和带 SYNTHETIC 标记的示例。新包没有替作者填写署名或选择许可证，最终发布元数据仍需由作者确认。
