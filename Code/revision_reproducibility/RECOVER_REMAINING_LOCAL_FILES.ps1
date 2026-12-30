param(
    [string]$Root = 'C:\GitHub\UCL-Research',
    [string]$Destination = (Join-Path $HOME ('Chaos_missing_sources_' + (Get-Date -Format 'yyyyMMdd_HHmmss')))
)
$ErrorActionPreference = 'Stop'
$rootPath = (Resolve-Path -LiteralPath $Root).Path.TrimEnd('\','/')
$destPath = [System.IO.Path]::GetFullPath($Destination)
if ($destPath.StartsWith($rootPath + '\', [StringComparison]::OrdinalIgnoreCase)) {
    throw 'Choose a destination outside the source repository.'
}
if (Test-Path -LiteralPath $destPath) { throw "Destination already exists: $destPath" }
New-Item -ItemType Directory -Path $destPath | Out-Null
$pattern = '^(P1_spectral_map_.*\.(py|ipynb)|linear_turing_.*\.(py|ipynb|npz|csv|json|png|pdf)|PDE_Computational_Regimes_REFEREE_v2_updated.*\.ipynb|Table_.*(codec|UME|pool).*\.(csv|json|npz)|FigC_codec_invariance\.(png|pdf)|FigB_overlay_pooled_DPC_D1_UME\.(png|pdf)|FigA_DNOS_convergence_pooled\.(png|pdf))$'
$files = @(Get-ChildItem -LiteralPath $rootPath -Recurse -File -ErrorAction SilentlyContinue | Where-Object { $_.Name -match $pattern -and $_.FullName -notmatch '\\(\.git|\.venv|__pycache__|node_modules)\\' })
$records = @(foreach ($f in $files) {
    $relative = $f.FullName.Substring($rootPath.Length).TrimStart('\','/')
    $target = Join-Path $destPath $relative
    New-Item -ItemType Directory -Path (Split-Path -Parent $target) -Force | Out-Null
    Copy-Item -LiteralPath $f.FullName -Destination $target
    [PSCustomObject]@{RelativePath=$relative; Bytes=$f.Length; SHA256=(Get-FileHash -LiteralPath $target -Algorithm SHA256).Hash; LastWriteTime=$f.LastWriteTimeUtc.ToString('o')}
})
$records | Export-Csv -Path (Join-Path $destPath 'RECOVERED_FILES.csv') -NoTypeInformation -Encoding UTF8
if ($files.Count -eq 0) { Write-Warning 'No matching files found. Check the repository root and any other research/data drives.'; exit 0 }
$zip = "$destPath.zip"
Compress-Archive -Path (Join-Path $destPath '*') -DestinationPath $zip
Write-Host "Recovered $($files.Count) matching files (copies only). Review before sharing: $zip"
