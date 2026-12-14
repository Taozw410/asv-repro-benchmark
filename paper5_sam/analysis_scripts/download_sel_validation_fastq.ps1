param(
    [string]$Projects = "PRJNA1512464,PRJNA1410387,PRJNA1294414,PRJNA1499978",
    [int]$Parallel = 8
)

$ErrorActionPreference = "Stop"
$root = "D:\CodexWork\mic-re\sel_external\sel_validation_20261129\projects"
$curl = "C:\Program Files\Git\mingw64\bin\curl.exe"
if (-not (Test-Path -LiteralPath $curl)) {
    $curl = (Get-Command curl.exe -ErrorAction Stop).Source
}

foreach ($project in ($Projects -split ",")) {
    $project = $project.Trim()
    $projectDir = Join-Path $root $project
    $rawDir = Join-Path $projectDir "raw"
    New-Item -ItemType Directory -Path $rawDir -Force | Out-Null
    $config = Join-Path $projectDir "curl_config.txt"
    $expected = Import-Csv -LiteralPath (Join-Path $projectDir "expected_fastq.csv")
    $missing = @(
        $expected | Where-Object {
            $path = Join-Path $rawDir $_.filename
            -not (Test-Path -LiteralPath $path) -or
                (Get-Item -LiteralPath $path).Length -ne [int64]$_.bytes
        }
    )
    if ($missing.Count -gt 0) {
        Write-Output "$project downloading $($missing.Count) files with $Parallel parallel connections"
        Push-Location $rawDir
        try {
            & $curl -4 --ssl-no-revoke --http1.1 --location --fail `
                --silent --show-error --retry 5 --retry-all-errors `
                --retry-delay 2 --parallel --parallel-max $Parallel `
                --remote-name-all --clobber --config $config
            if ($LASTEXITCODE -ne 0) {
                throw "curl failed for $project with exit code $LASTEXITCODE"
            }
        }
        finally {
            Pop-Location
        }
    }
    else {
        Write-Output "$project already has all expected file sizes"
    }

    $auditRows = @()
    $failed = @()
    foreach ($row in $expected) {
        $path = Join-Path $rawDir $row.filename
        $exists = Test-Path -LiteralPath $path
        $actualBytes = if ($exists) { (Get-Item -LiteralPath $path).Length } else { -1 }
        $actualMd5 = if ($exists -and $actualBytes -eq [int64]$row.bytes) {
            (Get-FileHash -LiteralPath $path -Algorithm MD5).Hash.ToLowerInvariant()
        }
        else {
            ""
        }
        $ok = $exists -and
            $actualBytes -eq [int64]$row.bytes -and
            $actualMd5 -eq $row.md5
        $auditRows += [pscustomobject]@{
            project_accession = $project
            run_accession = $row.run_accession
            mate = $row.mate
            filename = $row.filename
            expected_bytes = $row.bytes
            actual_bytes = $actualBytes
            expected_md5 = $row.md5
            actual_md5 = $actualMd5
            passed = $ok
        }
        if (-not $ok) {
            $failed += $row.filename
        }
    }
    $auditRows | Export-Csv -LiteralPath (Join-Path $projectDir "download_audit.csv") `
        -NoTypeInformation -Encoding utf8
    if ($failed.Count -gt 0) {
        throw "$project has $($failed.Count) failed FASTQ files: $($failed -join ', ')"
    }
    $gb = [math]::Round(($auditRows | Measure-Object actual_bytes -Sum).Sum / 1GB, 3)
    Write-Output "$project verified $($auditRows.Count)/$($expected.Count) files, $gb GB"
}
