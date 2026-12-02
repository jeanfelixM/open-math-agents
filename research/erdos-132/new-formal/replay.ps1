param(
    [string]$MathlibRoot = 'D:/CodexWork/LeftToSolve/mathlib',
    [string]$LeanBin = 'D:/CodexWork/LeftToSolve/lean-4.33.1-windows/bin/lean.exe'
)

$ErrorActionPreference = 'Stop'
$revision = '8c50928c7717ecd9409cd1afda9776eb951b90db'
$mathlibRevision = '0df444a360eaa60ab8c11dca51a86af692955474'
$upstream = 'https://github.com/lefttosolve2/open-math-agents.git'
$inputs = @(
    @{ Local='OMAStatements/S_erdos_132.lean'; Path='statements/erdos-132.lean'; Blob='dbd51d6176978b2a6a89be618e5deb0843295f57'; Hash='8BC4CD828D5CE8C1EB735EA4B3E9771E7ACD40D8FF26B0C9601645192123EFB2' }
    @{ Local='OMAReductions/R_erdos_132_R1.lean'; Path='reductions/erdos-132.R1.lean'; Blob='8251006dc208f183f4ee1af91a1d641a5fd0da69'; Hash='DEAA976B81B40616F982732A2DA9B56FB3D39D191571FFD44203966879C4AEEA' }
    @{ Local='factory.lean'; Path='proofs/erdos-132.R1.H2.lean'; Blob='d9de9f9f9638b8a56d9d032dafe6e0d455c07161'; Hash='0B2E2319655E460E55A0EE0A5F55AA3A9C1635A3DBE36B5C74363B5509B26F97' }
)

$previousLeanPath = $env:LEAN_PATH
try {
    $MathlibRoot = (Resolve-Path -LiteralPath $MathlibRoot).Path
    $mathlibHead = & git "-c" "safe.directory=$($MathlibRoot.Replace('\','/'))" -C $MathlibRoot rev-parse HEAD
    if ($LASTEXITCODE -ne 0 -or $mathlibHead -ne $mathlibRevision) {
        throw "Expected mathlib $mathlibRevision, got $mathlibHead"
    }
    $version = & $LeanBin --version
    if ($LASTEXITCODE -ne 0 -or $version -notmatch 'version 4\.33\.1[, ]') {
        throw "Expected Lean 4.33.1, got $version"
    }

    $build = Join-Path $PSScriptRoot '.public-replay-build'
    $cache = Join-Path $PSScriptRoot '.public-source-cache'
    [void][IO.Directory]::CreateDirectory($build)
    if (-not (Test-Path -LiteralPath (Join-Path $cache 'HEAD'))) {
        & git init --bare --quiet $cache
        if ($LASTEXITCODE -ne 0) { throw 'Could not initialize the local Git cache' }
    }
    $missing = @()
    foreach ($inputFile in $inputs) {
        & git "--git-dir=$cache" cat-file -e $inputFile.Blob 2>$null
        if ($LASTEXITCODE -ne 0) { $missing += $inputFile.Blob }
    }
    if ($missing.Count -gt 0) {
        Write-Output "Fetching $($missing.Count) pinned source blobs from $upstream at $revision"
        & git "--git-dir=$cache" fetch --quiet --no-tags $upstream @missing
        if ($LASTEXITCODE -ne 0) { throw 'Could not fetch the pinned source blobs' }
    }
    foreach ($inputFile in $inputs) {
        $path = Join-Path $build $inputFile.Local
        [void][IO.Directory]::CreateDirectory([IO.Path]::GetDirectoryName($path))
        if (-not (Test-Path -LiteralPath $path)) {
            # Copy the raw bytes. Piping Git through the shell can transcode its output.
            $process = [Diagnostics.Process]::new()
            $process.StartInfo.FileName = 'git'
            $process.StartInfo.Arguments = "cat-file blob $($inputFile.Blob)"
            $process.StartInfo.WorkingDirectory = $cache
            $process.StartInfo.UseShellExecute = $false
            $process.StartInfo.RedirectStandardOutput = $true
            $output = [IO.File]::Open($path, [IO.FileMode]::CreateNew)
            try {
                [void]$process.Start()
                $process.StandardOutput.BaseStream.CopyTo($output)
                $process.WaitForExit()
                if ($process.ExitCode -ne 0) { throw "Git could not read $($inputFile.Path)" }
            } finally {
                $output.Dispose()
                $process.Dispose()
            }
        }
        if ((Get-FileHash -LiteralPath $path).Hash -ne $inputFile.Hash) {
            throw "Pinned source hash mismatch in $path"
        }
    }

    $paths = @($build, (Join-Path $MathlibRoot '.lake/build/lib/lean'))
    foreach ($package in Get-ChildItem (Join-Path $MathlibRoot '.lake/packages') -Directory) {
        $paths += Join-Path $package.FullName '.lake/build/lib/lean'
    }
    $env:LEAN_PATH = $paths -join [IO.Path]::PathSeparator
    function Compile-Lean([string]$SourceRoot, [string]$Name) {
        Write-Output "Compiling $Name"
        $source = Join-Path $SourceRoot "$Name.lean"
        $output = Join-Path $build "$Name.olean"
        & $LeanBin "--root=$SourceRoot" -o $output $source
        if ($LASTEXITCODE -ne 0) { throw "Lean compilation failed in $source" }
    }
    Compile-Lean $build 'OMAStatements/S_erdos_132'
    Compile-Lean $build 'OMAReductions/R_erdos_132_R1'
    Compile-Lean $build 'factory'
    Compile-Lean $PSScriptRoot 'ThresholdPolynomial'
    Compile-Lean $PSScriptRoot 'RateInversion'
    Compile-Lean $PSScriptRoot 'PowerRate'
} finally {
    $env:LEAN_PATH = $previousLeanPath
}
