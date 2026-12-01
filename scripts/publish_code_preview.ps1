param(
    [string]$RepositoryUrl = 'https://github.com/myunlin906-cmd/meta_AD_MDD_code.git',
    [string]$Python = 'python',
    [string]$Git = 'git',
    [switch]$CheckOnly
)

$ErrorActionPreference = 'Stop'
$packageRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
function Invoke-Git {
    param([Parameter(Mandatory=$true)][string[]]$GitArguments)
    & $Git @GitArguments
    if ($LASTEXITCODE -ne 0) { throw ('Git failed: ' + ($GitArguments -join ' ')) }
}

& $Python (Join-Path $PSScriptRoot 'validate_public_preview.py')
if ($LASTEXITCODE -ne 0) { throw 'Public preview validation failed.' }
Invoke-Git -GitArguments @('--version')
if ($RepositoryUrl -notmatch '^https://github\.com/[^/]+/meta_AD_MDD_code(?:\.git)?/?$') {
    throw 'Use a separate meta_AD_MDD_code repository. The complete study repository is not an allowed destination.'
}
if ($CheckOnly) {
    Write-Host 'Public-preview preflight passed. No remote access or upload was performed.'
    return
}

# Require an empty, separately created remote. Never import research Git history.
$remoteRefs = @(Invoke-Git -GitArguments @('ls-remote', $RepositoryUrl))
if ($remoteRefs.Count -ne 0) {
    throw 'The destination already has Git references. Use a new empty code-preview repository; no remote history was changed.'
}
$allowlist = Get-Content -LiteralPath (Join-Path $packageRoot 'PUBLIC_ALLOWLIST.json') -Raw | ConvertFrom-Json
$workRoot = Join-Path ([IO.Path]::GetTempPath()) ('meta_AD_MDD_code_export_' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $workRoot | Out-Null
foreach ($relative in $allowlist.files) {
    $source = Join-Path $packageRoot $relative
    $destination = Join-Path $workRoot $relative
    New-Item -ItemType Directory -Path (Split-Path -Parent $destination) -Force | Out-Null
    Copy-Item -LiteralPath $source -Destination $destination
}
& $Python (Join-Path $workRoot 'scripts/validate_public_preview.py')
if ($LASTEXITCODE -ne 0) { throw 'Exported code preview validation failed.' }
Invoke-Git -GitArguments @('init', '-b', 'main', $workRoot)
Invoke-Git -GitArguments @('-C', $workRoot, 'remote', 'add', 'origin', $RepositoryUrl)
Invoke-Git -GitArguments (@('-C', $workRoot, 'add', '--') + @($allowlist.files))
Invoke-Git -GitArguments @('-C', $workRoot, 'commit', '-m', 'Add code preview with blank templates and synthetic demonstration')
Invoke-Git -GitArguments @('-C', $workRoot, 'push', '--set-upstream', 'origin', 'HEAD:refs/heads/main')
Write-Host ('Uploaded code preview to ' + $RepositoryUrl)
Write-Host ('Fresh local export checkout: ' + $workRoot)
