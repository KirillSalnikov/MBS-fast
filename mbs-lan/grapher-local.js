// Windows Script Host (JScript). The exporter appends the validated chart list.
var fs = new ActiveXObject("Scripting.FileSystemObject");
var root = fs.GetParentFolderName(WScript.ScriptFullName);
var stage = "start", context = "", logFile = fs.BuildPath(root, "Build-GPJ.log");

function report(message) {
    WScript.Echo(message);
    var log = fs.OpenTextFile(logFile, 8, true, -1);
    log.WriteLine(new Date().toLocaleString() + "  " + message);
    log.Close();
}

function required(value, label) {
    if (value === null || typeof value === "undefined")
        throw new Error(label + " returned NULL");
    return value;
}

function colorRef(rgb) {
    return parseInt(rgb.substr(5,2) + rgb.substr(3,2) + rgb.substr(1,2), 16);
}

function setAxis(axis, spec) {
    axis.AScale = spec.type === "log" ? 2 : 1;
    axis.Title.Text = spec.title;
    if (!spec.range) return;
    var low = spec.range[0], high = spec.range[1], tmp;
    if (spec.type === "log") {
        low = Math.pow(10,low);
        high = Math.pow(10,high);
    }
    if (low > high) {
        tmp = low; low = high; high = tmp;
        axis.Descending = true;
    }
    axis.AutoMin = false;
    axis.AutoMax = false;
    if (low >= axis.Max) axis.Max = high;
    axis.Min = low;
    axis.Max = high;
}

function drawPanel(doc, chart, panel, folder, seen) {
    var graph, curve, series, file, i, legend, entries = [];
    for (i=0; i<panel.series.length; i++) {
        series = panel.series[i];
        context = series.file;
        if (!/^curve-[0-9]+-[0-9]+\.csv$/.test(series.file)) throw new Error("Invalid CSV filename");
        stage = "copy CSV";
        file = fs.BuildPath(folder, series.file);
        fs.CopyFile(fs.BuildPath(fs.BuildPath(root,"data"),series.file),file,false);
        if (i === 0) {
            stage = "Shapes.AddLinePlotGraph";
            graph = required(doc.Shapes.AddLinePlotGraph(file,1,2),stage);
        } else {
            stage = "AddLinePlot";
            graph.AddLinePlot(file,1,2);
        }
        stage = "Plots.Item " + (i+1);
        curve = required(graph.Plots.Item(i+1),stage);
        if (series.mode !== "lines") {
            stage = "SetPlotType";
            curve.SetPlotType(series.mode === "markers" ? 28 : 29);
            curve = required(graph.Plots.Item(i+1),stage);
            stage = "Symbol";
            curve.Symbol.Set = "GSI Default Symbols";
            curve.Symbol.Index = series.symbol === "diamond" ? 6 : 12;
            curve.Symbol.Color = colorRef(series.markerColor);
            curve.Symbol.Size = series.markerSize/96;
        }
        if (series.mode !== "markers") {
            stage = "Line";
            curve.Line.ForeColor = colorRef(series.color);
            curve.Line.Width = series.width/96;
            if (series.dash === "dash") curve.Line.Style = "Dash";
        }
        if (!seen["$"+series.name]) {
            seen["$"+series.name] = true;
            entries.push(i+1);
        }
    }
    context = "";
    if (graph.Plots.Count !== panel.series.length) throw new Error("Incomplete plot list");
    if (entries.length) {
        stage = "AddLegend";
        // Populate large single-panel legends in one Grapher operation. Calling
        // AddEntry hundreds of times can fail partway through on older versions.
        if (chart.panels.length === 1 && entries.length > 64) {
            legend = required(graph.AddLegend(true),stage);
            if (legend.EntryCount === panel.series.length) {
                var keep = entries.length-1;
                for (i=panel.series.length; i>0; i--) {
                    if (entries[keep] === i) { keep--; continue; }
                    stage = "Legend.DeleteEntry " + i;
                    try { legend.DeleteEntry(i); }
                    catch (e) { report("Repeated labels kept in the legend."); break; }
                }
            }
            if (legend.EntryCount < entries.length) throw new Error("Incomplete automatic legend");
        } else {
            legend = required(graph.AddLegend(false),stage);
            for (i=0; i<entries.length; i++) {
                stage = "Legend.AddEntry " + entries[i];
                legend.AddEntry(graph.Plots.Item(entries[i]).Name);
            }
        }
    }
    for (i=0; i<panel.series.length; i++) {
        stage = "curve name " + (i+1);
        graph.Plots.Item(i+1).Name = panel.series[i].name;
    }
    if (entries.length) {
        for (i=1; i<=legend.EntryCount; i++) {
            stage = "Legend.EntryLinked " + i;
            legend.EntryLinked(i,true);
        }
    }
    stage = "X axis";
    var x = required(graph.Axes.Item(1),stage);
    setAxis(x,panel.xaxis);
    stage = "Y axis";
    setAxis(required(graph.Axes.Item(2),stage),chart.yaxis);
    stage = "layout";
    x.Length = 6.5*(panel.xaxis.domain[1]-panel.xaxis.domain[0]);
    graph.Left = 0.5+6.5*panel.xaxis.domain[0];
    graph.Top = 9.5;
    if (chart.panels.length === 1) graph.Title.Text = chart.title;
}

function buildOne(app, chart, base) {
    var target = base+".gpj", n = 1, i, seen = {};
    while (fs.FileExists(target)) target = base+"-"+(++n)+".gpj";
    stage = "create temporary folder";
    var job = fs.BuildPath(fs.GetSpecialFolder(2).Path,fs.GetTempName());
    fs.CreateFolder(job);
    var folder = fs.BuildPath(job,"data"), local = fs.BuildPath(job,fs.GetFileName(target));
    fs.CreateFolder(folder);
    report("Building " + target);
    stage = "Documents.Add";
    var doc = required(app.Documents.Add(),stage);
    for (i=0; i<chart.panels.length; i++) drawPanel(doc,chart,chart.panels[i],folder,seen);
    stage = "SaveAs GPJ";
    doc.SaveAs(local,2);
    stage = "Close saved GPJ";
    doc.Close();
    doc = null;
    if (!fs.FileExists(local) || !fs.GetFile(local).Size) throw new Error("Empty GPJ");
    stage = "verify embedded data in " + local;
    fs.MoveFolder(folder,fs.BuildPath(job,"used"));
    var check = required(app.Documents.Open(local),stage);
    if (check.Shapes.Count < chart.panels.length) throw new Error("Missing graph");
    check.Close();
    check = null;
    stage = "copy project from " + local;
    var pending = target+"."+fs.GetTempName();
    fs.CopyFile(local,pending,false);
    if (fs.GetFile(pending).Size !== fs.GetFile(local).Size) throw new Error("Copy size mismatch");
    fs.MoveFile(pending,target);
    report("Verified " + target);
    try { fs.DeleteFolder(job,true); } catch (cleanup) { report("Temporary files: "+job); }
}

function buildProjects(charts) {
    var outDir = fs.BuildPath(root,"Projects"), i, name, base, skipped = 0;
    var resume = WScript.Arguments.Named.Exists("resume");
    try {
        report("GPJ builder 3 / Windows Script Host " + WScript.Version);
        stage = "create Projects";
        if (!fs.FolderExists(outDir)) fs.CreateFolder(outDir);
        stage = "Grapher.Application";
        var app = required(new ActiveXObject("Grapher.Application"),stage);
        app.Visible = true;
        for (i=0; i<charts.length; i++) {
            name = charts[i].projectName || "";
            if (!/^[0-9]{2,4}_[A-Za-z0-9_-]{1,80}$/.test(name)) name = "Graph-"+(i+1);
            report("["+(i+1)+"/"+charts.length+"] "+name);
            base = fs.BuildPath(outDir,name);
            if (resume && fs.FileExists(base+".gpj") && fs.GetFile(base+".gpj").Size > 0) {
                skipped++;
                report("Keeping existing " + base + ".gpj");
                continue;
            }
            buildOne(app,charts[i],base);
        }
        report("Completed: " + (charts.length-skipped) + " new, " + skipped + " kept in " + outDir);
    } catch (err) {
        report("ERROR " + stage + " " + context + " / " + err.number + " / " + (err.description || err.message));
        WScript.Quit(1);
    }
}
