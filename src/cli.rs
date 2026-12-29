//! CLI 负责外部 I/O。标准输出中的计算结果始终是单个纯 JSON 对象。

use std::fs;
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use anyhow::{Context, Result, ensure};
use clap::Parser;
use tempfile::NamedTempFile;

use crate::{LayerType, Method, equivalent, parse};

#[derive(Parser)]
#[command(
    version,
    about = "从 TSV、C4 或 BGA 单层 JSON 计算 kx、ky、kz、density、specific_heat",
    after_help = r#"满方阵 C4/BGA 默认使用 green（面内 X16、厚向 G4）。
可设置 "method": "closed" 复现原默认结果，也可选 compact 或 fem 对照。
满方阵 TSV 默认使用 multipole。非满布或只给总数与面积时默认使用 mg。
示例  arrayeq examples/c4.json -o out/c4.json"#
)]
struct Args {
    /// UTF-8 配置文件，传入 - 或省略时读取标准输入
    #[arg(default_value = "-")]
    config: PathBuf,

    /// 输出 JSON 文件，传入 - 或省略时只写入标准输出
    #[arg(short, long)]
    output: Option<PathBuf>,
}

/// 在同一目录落盘，完整写入成功后再替换目标文件。
fn publish(path: &Path, input: Option<&Path>, bytes: &[u8]) -> Result<()> {
    ensure!(
        path.file_name().is_some() && !path.as_os_str().to_string_lossy().trim().is_empty(),
        "output 必须指定文件名"
    );
    match fs::symlink_metadata(path) {
        Ok(meta) => {
            ensure!(
                meta.is_file(),
                "output 必须是普通文件，不能是目录或符号链接"
            );
            if let Some(input) = input {
                ensure!(
                    !same_file::is_same_file(input, path).context("无法比对输入输出文件")?,
                    "输出不能覆盖输入配置"
                );
            }
        }
        Err(err) if err.kind() == io::ErrorKind::NotFound => {}
        Err(err) => return Err(err).context("无法检查输出文件"),
    }
    let dir = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(dir).context("无法创建输出目录")?;
    let mut temp = NamedTempFile::new_in(dir).context("无法创建临时文件")?;
    temp.write_all(bytes)?;
    temp.flush()?;
    temp.persist(path).context("无法发布输出文件")?;
    Ok(())
}

fn execute(args: Args) -> Result<()> {
    let input = (args.config != Path::new("-")).then_some(args.config.as_path());
    let bytes = if let Some(path) = input {
        fs::read(path).with_context(|| format!("无法读取配置 {}", path.display()))?
    } else {
        let mut buf = Vec::new();
        io::stdin()
            .lock()
            .read_to_end(&mut buf)
            .context("无法读取标准输入")?;
        buf
    };
    let config = parse(&bytes)?;
    let result = equivalent(&config)?;
    if config.kind == LayerType::Tsv && config.liner_thickness_um.is_none() {
        eprintln!("arrayeq: 未提供 liner_thickness_um，按无衬层估计。若确认无衬层，请显式填写 0。");
    }
    if config.method == Method::Fem
        && (config.count.is_some_and(|n| n > 0)
            || config.occupancy.is_some_and(|q| q > 0.0 && q < 1.0))
    {
        eprintln!("arrayeq: FEM 按实际面密度构建等节距方阵单胞，无法还原局部缺位。");
    }
    let mut json = serde_json::to_vec_pretty(&result)?;
    json.push(b'\n');
    if let Some(path) = args.output.as_deref().filter(|p| *p != Path::new("-")) {
        publish(path, input, &json).with_context(|| format!("无法写入 {}", path.display()))
    } else {
        let mut out = io::stdout().lock();
        out.write_all(&json).context("无法写入标准输出")?;
        out.flush().context("无法刷新标准输出")
    }
}

pub fn main() -> ExitCode {
    match execute(Args::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("arrayeq: {error:#}");
            ExitCode::FAILURE
        }
    }
}
