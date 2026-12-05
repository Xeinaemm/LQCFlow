# Standalone scalar C build.
[CmdletBinding()]
param([string]$CMake = '')
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$windows = $env:OS -eq 'Windows_NT'
$objDirectory = Join-Path $PSScriptRoot 'obj'
$toolsDirectory = Join-Path $PSScriptRoot '.tools'
$binDirectory = New-Item -ItemType Directory -Force -Path (Join-Path $PSScriptRoot 'bin')
$planckDataDirectory = Join-Path $objDirectory 'planck_data'
New-Item -ItemType Directory -Force -Path $planckDataDirectory | Out-Null
$toolName = if ($windows) { 'clang-format.exe' } else { 'clang-format' }
$localFormatter = Join-Path $toolsDirectory $toolName

function Expand-PlanckLikelihoodData() {
    $name = 'COM_Likelihood_Data-baseline_R3.00.tar.gz'
    $archive = Join-Path $planckDataDirectory $name
    $expectedHash = '0B73171E3ACC671C28184466A45485A2D1C1D93676B832ABDFE688C7B04024E6'
    if (!(Test-Path -LiteralPath $archive -PathType Leaf) -or
        (Get-FileHash -LiteralPath $archive).Hash -ne $expectedHash) {
        $bundled = Join-Path $toolsDirectory $name
        if (!(Test-Path -LiteralPath $bundled -PathType Leaf) -or
            (Get-FileHash -LiteralPath $bundled).Hash -ne $expectedHash) {
            throw 'The bundled Planck PR3 archive failed verification.'
        }
        Copy-Item -LiteralPath $bundled -Destination $archive -Force
    }
    $baseline = Join-Path $planckDataDirectory 'baseline'
    $required = @(
        'plc_3.0/low_l/commander/commander_dx12_v3_2_29.clik',
        'plc_3.0/low_l/simall/simall_100x143_offlike5_EE_Aplanck_B.clik',
        'plc_3.0/hi_l/plik/plik_rd12_HM_v22b_TTTEEE.clik',
        'plc_3.0/lensing/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8.clik_lensing'
    )
    $missing = @($required | Where-Object { -not (Test-Path -LiteralPath (Join-Path $baseline $_) -PathType Container) })
    if ($missing.Count -eq 0) { return }
    $staging = Join-Path $planckDataDirectory ".extract-$([guid]::NewGuid())"
    New-Item -ItemType Directory -Path $staging | Out-Null
    try {
        & tar -xzf $archive -C $staging
        if ($LASTEXITCODE -ne 0) { throw 'Could not unpack the verified Planck PR3 archive.' }
        $stagedBaseline = Join-Path $staging 'baseline'
        foreach ($component in $required) {
            if (-not (Test-Path -LiteralPath (Join-Path $stagedBaseline $component) -PathType Container)) {
                throw "Planck PR3 archive is missing $component."
            }
        }
        $resolvedStage = (Resolve-Path -LiteralPath $stagedBaseline).Path
        if ([IO.Path]::GetDirectoryName($resolvedStage) -ne $staging -or
            [IO.Path]::GetDirectoryName($baseline) -ne $planckDataDirectory) {
            throw 'Unexpected Planck cache path.'
        }
        if (Test-Path -LiteralPath $baseline) {
            $resolvedBaseline = (Resolve-Path -LiteralPath $baseline).Path
            if ($resolvedBaseline -ne $baseline) { throw 'Unexpected existing Planck cache path.' }
            [IO.Directory]::Move($baseline, "$baseline.incomplete-$([guid]::NewGuid())")
        }
        [IO.Directory]::Move($resolvedStage, $baseline)
    }
    finally {
        $resolved = (Resolve-Path -LiteralPath $staging).Path
        if ([IO.Path]::GetDirectoryName($resolved) -eq $planckDataDirectory) {
            Remove-Item -LiteralPath $resolved -Recurse -Force
        }
    }
}

function RunClangFormatter() {
    $formatter = Get-Command clang-format -CommandType Application -ErrorAction SilentlyContinue
    $formatterPath = if ($formatter) { $formatter.Source } else { $localFormatter }
    $style = Join-Path $PSScriptRoot '.clang-format'
    $sourceDirectories = 'source', 'include', 'tests' | ForEach-Object { Join-Path $PSScriptRoot $_ }
    $files = @(Get-ChildItem -LiteralPath $sourceDirectories -Recurse -File |
        Where-Object { $_.Extension -in '.c', '.h' } |
        ForEach-Object { $_.FullName })
    & $formatterPath "--style=file:$style" -i @files
    if ($LASTEXITCODE -ne 0) { throw 'ClangFormat failed.' }
    Write-Host "Formatted $($files.Count) C source and header files."
}

Push-Location -LiteralPath $PSScriptRoot

try {
    Expand-PlanckLikelihoodData
    RunClangFormatter

    $parallelJobs = [Math]::Max(1, [Environment]::ProcessorCount)
    $vs = $null
    $generator = 'Unix Makefiles'
    $suffix = ''
    $cmakeBuildDirectory = $objDirectory
    $ninjaPath = ''
    if ($windows) {
        $generator = 'Ninja'
        $suffix = '.exe'
        $vswhere = Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe'
        if (Test-Path -LiteralPath $vswhere) {
            $paths = @(& $vswhere -latest -products '*' -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath)
            if ($LASTEXITCODE -ne 0) { throw 'vswhere failed.' }
            if ($paths.Count -gt 0) { $vs = $paths[0].Trim() }
        }
        $ninja = Get-Command ninja -CommandType Application -ErrorAction SilentlyContinue
        if ($ninja) {
            $ninjaPath = $ninja.Source
        }
        elseif ($vs) {
            $candidate = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake\Ninja\ninja.exe'
            if (Test-Path -LiteralPath $candidate) { $ninjaPath = $candidate }
        }
        if (-not $ninjaPath) { throw 'Ninja is required for parallel Windows builds. Install it or add it to PATH.' }

        $cache = Join-Path $objDirectory 'CMakeCache.txt'
        if (Test-Path -LiteralPath $cache) {
            $configuredGenerator = Select-String -LiteralPath $cache -Pattern '^CMAKE_GENERATOR:INTERNAL=' |
            Select-Object -First 1
            if ($configuredGenerator -and $configuredGenerator.Line -ne 'CMAKE_GENERATOR:INTERNAL=Ninja') {
                $cmakeBuildDirectory = Join-Path $objDirectory 'ninja'
            }
        }
        $parallelCache = Join-Path $cmakeBuildDirectory 'CMakeCache.txt'
        if ((Test-Path -LiteralPath $parallelCache) -and
            -not (Select-String -LiteralPath $parallelCache -Pattern '^CMAKE_GENERATOR:INTERNAL=Ninja$')) {
            throw "Build directory '$cmakeBuildDirectory' is configured for a different generator."
        }
    }
    if (-not $CMake) {
        $found = Get-Command "cmake$suffix" -ErrorAction SilentlyContinue
        if ($found) { $CMake = $found.Source }
        elseif ($vs) {
            $candidate = Join-Path $vs 'Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe'
            if (Test-Path -LiteralPath $candidate) { $CMake = $candidate }
        }
    }
    if (-not $CMake) { throw 'CMake 3.20 or newer is required.' }
    if ($windows) {
        if ($vs) {
            $devShell = Join-Path $vs 'Common7\Tools\Launch-VsDevShell.ps1'
            if (-not (Test-Path -LiteralPath $devShell)) { throw 'Developer PowerShell not found.' }
            & $devShell -Arch amd64 -HostArch amd64 -SkipAutomaticLocation
        }
        if (-not (Get-Command cl.exe -ErrorAction SilentlyContinue) -or
            -not (Test-Path -LiteralPath $ninjaPath)) {
            throw 'Install x64 MSVC Build Tools, the Windows SDK, and Ninja, then rerun from x64 Developer PowerShell.'
        }
    }
    $configureArguments = @(
        '-S', '.', '-B', $cmakeBuildDirectory, '-G', $generator,
        '-DCMAKE_BUILD_TYPE=Release',
        "-DLQCFLOW_WORKERS=$parallelJobs",
        "-DLQCFLOW_TASK_TIMEOUT=1800"
    )
    if ($windows) { $configureArguments += "-DCMAKE_MAKE_PROGRAM=$ninjaPath" }
    & $CMake @configureArguments
    if ($LASTEXITCODE -ne 0) { throw 'Configuration failed.' }
    & $CMake --build $cmakeBuildDirectory --parallel $parallelJobs
    if ($LASTEXITCODE -ne 0) { throw 'Compilation failed.' }
    & $CMake --install $cmakeBuildDirectory --prefix $binDirectory
    if ($LASTEXITCODE -ne 0) { throw 'Installation failed.' }
    & (Join-Path $binDirectory "lqcflow$suffix") build-check
    if ($LASTEXITCODE -ne 0) { throw 'Installed executable-pair verification failed.' }
    $ctest = Join-Path (Split-Path -Parent (Get-Command $CMake).Source) "ctest$suffix"
    if (-not (Test-Path -LiteralPath $ctest)) { throw 'CTest not found.' }
    & $ctest --test-dir $cmakeBuildDirectory --parallel $parallelJobs --output-on-failure
    if ($LASTEXITCODE -ne 0) { throw 'C qualification failed.' }
}
finally {
    Pop-Location
}
