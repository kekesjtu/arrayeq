#Requires -Version 5.1
# Build the Windows CLI, then package the binary and the complete Rust project.
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.IO.Compression.FileSystem
$root = Split-Path -Parent $PSScriptRoot
Push-Location -LiteralPath $root
try {
    $artifacts = cargo build --release --locked --bin arrayeq --target x86_64-pc-windows-msvc --message-format=json-render-diagnostics
    if ($LASTEXITCODE -ne 0) { throw 'cargo build failed' }
    $binary = $artifacts | ForEach-Object { ConvertFrom-Json -InputObject $_ } |
        Where-Object { $_.reason -eq 'compiler-artifact' -and $_.target.name -eq 'arrayeq' -and $_.executable } |
        Select-Object -ExpandProperty executable -Last 1
    if (-not $binary) { throw 'cargo did not report an executable' }

    $release = Join-Path $root 'release'
    New-Item -ItemType Directory -Path $release -Force | Out-Null
    Copy-Item -LiteralPath $binary -Destination (Join-Path $release 'arrayeq.exe') -Force

    $sources = @('AGENTS.md', 'README.md', 'Cargo.toml', 'Cargo.lock', '.gitignore', 'release\arrayeq.exe')
    $sources += Get-ChildItem -LiteralPath 'src','tests','benches','tools','examples','cases','docs' -File -Recurse |
        ForEach-Object { $_.FullName.Substring($root.Length + 1) }

    $temp = Join-Path $release ([IO.Path]::GetRandomFileName())
    $archive = [IO.Compression.ZipFile]::Open($temp, [IO.Compression.ZipArchiveMode]::Create)
    try {
        foreach ($file in $sources) {
            $name = 'arrayeq/' + $file.Replace('\', '/')
            [IO.Compression.ZipFileExtensions]::CreateEntryFromFile($archive, (Join-Path $root $file), $name) | Out-Null
        }
    } finally {
        $archive.Dispose()
    }
    $zip = Join-Path $release 'arrayeq-windows-x64.zip'
    Move-Item -LiteralPath $temp -Destination $zip -Force
    Write-Output $zip
} finally {
    Pop-Location
}
