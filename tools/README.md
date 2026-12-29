# 发布工具

`release.ps1` 将 Windows x64 版程序和 Rust 项目打包到 `release/`。需要 Windows、PowerShell 5.1 或更高版本，以及支持 `x86_64-pc-windows-msvc` 的 Rust 和 MSVC 链接器。日常运行已有的 `arrayeq.exe` 无需这些工具。

在项目根目录运行以下命令。

```powershell
cargo test --locked --release
.\tools\release.ps1
```

脚本读取当前源码与 Cargo.lock，以 release 配置构建。输出 `release\arrayeq.exe` 和 `release\arrayeq-windows-x64.zip`。已有同名的本地产物会被替换。归档内含程序、源码、Cargo 清单、锁文件、测试、`benches/` 基准程序、示例、案例、文档及本工具，不含 Git 历史和构建缓存。
