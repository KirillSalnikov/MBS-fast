# Start in the interactive Windows account that runs Golden Software Grapher.
param([Parameter(Mandatory=$true)][string]$Exchange)
$ErrorActionPreference = 'Stop'
$Exchange = (Get-Item -LiteralPath $Exchange).FullName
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
            $index=$graph.Plots.Count
            $curve=$graph.Plots.Item($index)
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

function Convert-Project ($job) {
    $local = Join-Path ([IO.Path]::GetTempPath()) ([Guid]::NewGuid().ToString())
    $null = [IO.Directory]::CreateDirectory($local)
    $app = $doc = $check = $null
    try {
        $charts = ConvertFrom-Json -InputObject ([IO.File]::ReadAllText((Join-Path $job 'charts.json')))
        $charts = @($charts)
        $data = Join-Path $local 'data'
        Copy-Item -LiteralPath (Join-Path $job 'data') -Destination $data -Recurse
        $app = New-Object -ComObject Grapher.Application
        $doc = $app.Documents.Add()
        for ($i=0; $i -lt $charts.Count; $i++) {
            if ($i -gt 0) { $null = $doc.AddPage('Graph ' + ($i+1)); $doc.SetActivePage($i+1) }
            Write-Chart $doc $charts[$i] $data
        }
        if ($charts.Count -gt 1) { $doc.SetActivePage(1) }
        $target = Join-Path $local 'result.gpj'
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
        Copy-Item -LiteralPath $target -Destination (Join-Path $job 'writing.gpj')
        Rename-Item -LiteralPath (Join-Path $job 'writing.gpj') -NewName 'result.gpj'
    } finally {
        if ($null -ne $check) { $check.Close() }
        if ($null -ne $doc) { $doc.Close() }
        if ($null -ne $app -and $app.Documents.Count -eq 0) { $app.Quit() }
        Remove-Item -LiteralPath $local -Recurse -Force
    }
}

if ($null -eq [type]::GetTypeFromProgID('Grapher.Application')) { throw 'Grapher is unavailable in this Windows account' }
$online = Join-Path $Exchange 'worker.online'
while ($true) {
    [IO.File]::WriteAllText($online, [DateTime]::UtcNow.ToString('o'))
    foreach ($dir in Get-ChildItem -LiteralPath $Exchange -Directory -Filter 'gpj-*') {
        $ready = Join-Path $dir.FullName 'ready'
        if (!(Test-Path -LiteralPath $ready)) { continue }
        try { Rename-Item -LiteralPath $ready -NewName 'working' } catch { continue }
        try { Convert-Project $dir.FullName } catch {
            Write-Warning $_.Exception.Message
            if (Test-Path -LiteralPath $dir.FullName) {
                [IO.File]::WriteAllText((Join-Path $dir.FullName 'error.txt'), 'Conversion failed')
            }
        }
    }
    Start-Sleep -Seconds 1
}
