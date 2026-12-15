# Start in the interactive Windows account that runs Golden Software Grapher.
param(
    [Parameter(Mandatory=$true, ParameterSetName='Server')][string]$Exchange,
    [Parameter(Mandatory=$true, ParameterSetName='Local')][switch]$LocalBuild
)
$ErrorActionPreference = 'Stop'
function Log-Project ($message) {
    $line = ('{0}  {1}' -f (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'), $message)
    Write-Host $line
    [IO.File]::AppendAllText($script:logPath, $line + [Environment]::NewLine, [Text.Encoding]::Unicode)
}

function Set-GraphAxis ($axis, $axisSpec) {
    if ($axisSpec.type -eq 'log') { $axis.AScale = 2 } else { $axis.AScale = 1 }
    $axis.Title.Text = [string]$axisSpec.title
    if ($null -ne $axisSpec.range) {
        $lo = [double]$axisSpec.range[0]
        $hi = [double]$axisSpec.range[1]
        if ($axisSpec.type -eq 'log') { $lo = [math]::Pow(10,$lo); $hi = [math]::Pow(10,$hi) }
        if ($lo -gt $hi) { $axis.Descending = $true; $lo,$hi = $hi,$lo }
        $axis.AutoMin = $false
        $axis.AutoMax = $false
        if ($lo -ge $axis.Max) { $axis.Max = $hi; $axis.Min = $lo }
        else { $axis.Min = $lo; $axis.Max = $hi }
    }
}
function ColorRef ($color) {
    return [Convert]::ToInt32(($color.Substring(5,2)+$color.Substring(3,2)+$color.Substring(1,2)),16)
}
function Write-Chart ($doc, $chart, $dataDir) {
    $labels = @{}
    foreach ($panel in $chart.panels) {
        $graph=$null
        $legendEntries=@()
        foreach ($series in $panel.series) {
            if ($series.file -cnotmatch '^curve-[0-9]+-[0-9]+\.csv$') { throw 'Invalid data file name' }
            $data=Join-Path $dataDir $series.file
            if ($null -eq $graph) {
                $graph=$doc.Shapes.AddLinePlotGraph($data,1,2)
            } else { $null=$graph.AddLinePlot($data,1,2) }
            if ($null -eq $graph) { throw "AddLinePlotGraph returned NULL for $data" }
            $index=$graph.Plots.Count
            $curve=$graph.Plots.Item($index)
            if ($null -eq $curve) { throw "Plot $index returned NULL for $data" }
            if ($series.mode -ne 'lines') {
                $plotType=if ($series.mode -eq 'markers') {28} else {29}
                $curve.SetPlotType($plotType)
                $curve=$graph.Plots.Item($index)
            }
            if (!$labels.ContainsKey($series.name)) {
                $labels[$series.name]=$true
                $legendEntries+=,$curve
            }
            if ($series.mode -ne 'markers') {
                $curve.Line.ForeColor=(ColorRef $series.color)
                $curve.Line.Width=[double]$series.width/96.0
                if ($series.dash -eq 'dash') { $curve.Line.Style='Dash' }
            }
            if ($series.mode -ne 'lines') {
                $curve.Symbol.Set='GSI Default Symbols'
                $curve.Symbol.Index=if ($series.symbol -eq 'diamond') {6} else {12}
                $curve.Symbol.Color=(ColorRef $series.markerColor)
                $curve.Symbol.Size=[double]$series.markerSize/96.0
            }
        }
        if ($legendEntries.Count) {
            $legend=$graph.AddLegend($false)
            if ($null -eq $legend) { throw "AddLegend returned NULL" }
            foreach ($plot in $legendEntries) {
                $null=$legend.AddEntry($plot.Name)
            }
        }
        for ($i=0; $i -lt $panel.series.Count; $i++) {
            $curve=$graph.Plots.Item($i+1)
            $curve.Name=[string]$panel.series[$i].name
        }
        if ($legendEntries.Count) {
            for ($entry=1; $entry -le $legend.EntryCount; $entry++) {
                $null=$legend.EntryLinked([int16]$entry,$true)
            }
        }
        $x=$graph.Axes.Item(1)
        $y=$graph.Axes.Item(2)
        Set-GraphAxis $x $panel.xaxis
        Set-GraphAxis $y $chart.yaxis
        $x.Length=6.5*($panel.xaxis.domain[1]-$panel.xaxis.domain[0])
        $graph.Left=0.5+6.5*$panel.xaxis.domain[0]
        $graph.Top=9.5
        if ($chart.panels.Count -eq 1) {$graph.Title.Text=$chart.title}
    }
}

function Read-Charts ($job) {
    $json = [IO.File]::ReadAllText((Join-Path $job 'charts.json'))
    if (Get-Command ConvertFrom-Json -ErrorAction SilentlyContinue) {
        ConvertFrom-Json -InputObject $json
    } else {
        # Windows PowerShell 2 lacks ConvertFrom-Json.
        $assembly = [Reflection.Assembly]::LoadWithPartialName('System.Web.Extensions')
        if (!$assembly) { throw 'JSON reader unavailable. Use Windows PowerShell 5.1.' }
        $reader = New-Object System.Web.Script.Serialization.JavaScriptSerializer
        $reader.MaxJsonLength = [int]::MaxValue
        $reader.DeserializeObject($json)
    }
}

function File-Digest ($filePath) {
    $stream = [IO.File]::OpenRead($filePath)
    try {
        $sha = [Security.Cryptography.SHA256]::Create()
        try { [BitConverter]::ToString($sha.ComputeHash($stream)) }
        finally { $sha.Dispose() }
    } finally { $stream.Dispose() }
}

function Convert-Project ($job, $charts, $destination) {
    if (!$charts.Count) { throw 'Empty chart list' }
    $local = Join-Path ([IO.Path]::GetTempPath()) ([Guid]::NewGuid().ToString())
    $null = [IO.Directory]::CreateDirectory($local)
    $app = $doc = $check = $null
    try {
        $data = Join-Path $local 'data'
        $null = [IO.Directory]::CreateDirectory($data)
        foreach ($chart in $charts) {
            foreach ($panel in $chart.panels) {
                foreach ($series in $panel.series) {
                    if ($series.file -cnotmatch '^curve-[0-9]+-[0-9]+\.csv$') { throw 'Invalid worksheet name' }
                    $file = [string]$series.file
                    [IO.File]::Copy((Join-Path (Join-Path $job 'data') $file), (Join-Path $data $file))
                }
            }
        }
        $app = New-Object -ComObject Grapher.Application
        if ($null -eq $app) { throw 'Grapher.Application returned NULL' }
        $app.Visible = $true
        $documents = $app.Documents
        if ($null -eq $documents) { throw 'Grapher.Documents returned NULL' }
        $doc = $documents.Add()
        if ($null -eq $doc) { throw 'Documents.Add returned NULL' }
        for ($i=0; $i -lt $charts.Count; $i++) {
            if ($i -gt 0) { $null = $doc.AddPage('Graph ' + ($i+1)); $doc.SetActivePage($i+1) }
            Write-Chart $doc $charts[$i] $data
        }
        if ($charts.Count -gt 1) { $doc.SetActivePage(1) }
        $target = Join-Path $local ([IO.Path]::GetFileName($destination))
        $doc.SaveAs($target,2)
        $doc.Close()
        $doc = $null
        # The project must reopen without its external worksheets.
        Rename-Item -LiteralPath $data -NewName 'used-worksheets'
        $check = $app.Documents.Open($target)
        for ($i=0; $i -lt $charts.Count; $i++) {
            if ($charts.Count -gt 1) { $check.SetActivePage($i+1) }
            if ($check.Shapes.Count -lt $charts[$i].panels.Count) { throw 'Incomplete project' }
        }
        $check.Close()
        $check = $null
        if ((Get-Item -LiteralPath $target).Length -eq 0) { throw 'Empty project' }
        $pending = $destination + '.partial'
        [IO.File]::Copy($target, $pending)
        try {
            if ((File-Digest $target) -ne (File-Digest $pending)) {
                throw 'Project copy check failed'
            }
            [IO.File]::Move($pending, $destination)
        } finally {
            if ([IO.File]::Exists($pending)) { [IO.File]::Delete($pending) }
        }
    } finally {
        if ($null -ne $check) { $check.Close() }
        if ($null -ne $doc) { $doc.Close() }
        if ($null -ne $app -and $app.Documents.Count -eq 0) { $app.Quit() }
        Remove-Item -LiteralPath $local -Recurse -Force
    }
}

function Build-LocalProjects ($root) {
    # Never remove the input folder. It holds the user's unpacked worksheets.
    $work = $null
    foreach ($candidate in @($root, (Join-Path $root 'inputs'))) {
        if ([IO.File]::Exists((Join-Path $candidate 'charts.json')) -and
            [IO.Directory]::Exists((Join-Path $candidate 'data'))) {
            $work = $candidate
            break
        }
    }
    if (!$work) {
        if ([IO.File]::Exists((Join-Path $root 'inputs.zip'))) {
            throw 'Extract inputs.zip into the inputs folder next to Build-GPJ.cmd and run it again.'
        }
        throw 'Extract the whole package first. charts.json and the data folder are required.'
    }
    $charts = @(Read-Charts $work)
    if (!$charts.Count) { throw 'No graphs in charts.json' }
    $outDir = Join-Path $root 'Projects'
    $null = [IO.Directory]::CreateDirectory($outDir)
    $script:logPath = Join-Path $root 'Build-GPJ.log'
    Log-Project ("GPJ builder 3 / PowerShell " + $PSVersionTable.PSVersion)
    $failed = 0
    for ($i=0; $i -lt $charts.Count; $i++) {
        $name = [string]$charts[$i].projectName
        if ($name -cnotmatch '^[0-9]{2,4}_[A-Za-z0-9_-]{1,80}$') { $name = 'Graph-{0:D3}' -f ($i+1) }
        $output = Join-Path $outDir ($name + '.gpj')
        $n = 1
        while (Test-Path -LiteralPath $output) {
            $n++
            $output = Join-Path $outDir ($name + '-' + $n + '.gpj')
        }
        Log-Project ('[{0}/{1}] {2}' -f ($i+1),$charts.Count,$output)
        try {
            # One GPJ per chart also works on Grapher versions without AddPage.
            Convert-Project $work @($charts[$i]) $output
        } catch {
            $failed++
            $failure = $_
            Log-Project ($failure.Exception.Message + ' ' + $failure.InvocationInfo.PositionMessage + ' ' + $failure.ScriptStackTrace)
            break
        }
    }
    if ($failed) { throw "Stopped on the first failure. See Build-GPJ.log." }
    Write-Host "Saved and reopened $($charts.Count) project(s) in $outDir"
}

if ($null -eq [type]::GetTypeFromProgID('Grapher.Application')) { throw 'Grapher is unavailable in this Windows account' }
if ($LocalBuild) {
    Build-LocalProjects ([IO.Path]::GetDirectoryName($MyInvocation.MyCommand.Path))
    return
}
$Exchange = (Get-Item -LiteralPath $Exchange).FullName
$online = Join-Path $Exchange 'worker.online'
while ($true) {
    [IO.File]::WriteAllText($online, [DateTime]::UtcNow.ToString('o'))
    foreach ($dir in Get-ChildItem -LiteralPath $Exchange -Directory -Filter 'gpj-*') {
        $ready = Join-Path $dir.FullName 'ready'
        if (!(Test-Path -LiteralPath $ready)) { continue }
        try { Rename-Item -LiteralPath $ready -NewName 'working' } catch { continue }
        try {
            Convert-Project $dir.FullName @(Read-Charts $dir.FullName) (Join-Path $dir.FullName 'result.gpj')
        } catch {
            Write-Warning $_.Exception.Message
            if (Test-Path -LiteralPath $dir.FullName) {
                [IO.File]::WriteAllText((Join-Path $dir.FullName 'error.txt'), 'Conversion failed')
            }
        }
    }
    Start-Sleep -Seconds 1
}
