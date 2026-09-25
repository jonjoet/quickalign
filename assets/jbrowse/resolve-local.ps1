$ErrorActionPreference = 'Stop'
$root = (Resolve-Path -LiteralPath $PSScriptRoot).Path
$bundleName = Split-Path -Leaf $root
$sample = $bundleName -replace '\.jbrowse$', ''
$template = Join-Path $root 'local.template.jbrowse'
$out = Join-Path $root ($sample + '.local.jbrowse')
$tmp = $out + '.tmp.' + $PID
$rootJson = ConvertTo-Json -Compress $root
$escaped = $rootJson.Substring(1, $rootJson.Length - 2)
$content = [IO.File]::ReadAllText($template).Replace('__QUICKALIGN_BUNDLE_ROOT__', $escaped)
try {
    [IO.File]::WriteAllText($tmp, $content, [Text.UTF8Encoding]::new($false))
    Move-Item -Force -LiteralPath $tmp -Destination $out
} finally {
    if (Test-Path -LiteralPath $tmp) { Remove-Item -LiteralPath $tmp -Force }
}
Write-Host "Created $out"
Write-Host 'Open this file in JBrowse Desktop 4.3.0.'
