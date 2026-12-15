' Synthetic demonstration data only.
' MBS-fast. Grapher 11: Developer > Recorder > Run, then select this .bas.
' Alternatively: View > Display > Script Manager. Open this .bas there and press Run.
' Newer Grapher versions also offer Automation > Scripts > Run.
' The CSV points after End Sub belong to this drawing.
Sub Main
    Dim fs As Object, app As Object, doc As Object, graph As Object, curve As Object
    Dim sizeLegend As Object, stage As String, entry As Long
    Dim src As Object, csv As Object, folder As String, sourcePath As String, target As String
    Dim inputRow As String, sheetFile As String, n As Long, labelText As String
    On Error GoTo ExportFailed
    stage = "Read worksheets"
    Set fs = CreateObject("Scripting.FileSystemObject")
    sourcePath = fs.BuildPath(MacroDir, "MBS-demo.bas")
    If Not fs.FileExists(sourcePath) Then sourcePath = GetFilePath$(,"bas",,"Select the downloaded MBS Grapher script",0)
    If sourcePath = "" Then Exit Sub
    target = fs.BuildPath(fs.GetParentFolderName(sourcePath), fs.GetBaseName(sourcePath) & ".gpj")
    n = 1
    Do While fs.FileExists(target)
        n = n + 1
        target = fs.BuildPath(fs.GetParentFolderName(sourcePath), fs.GetBaseName(sourcePath) & "-" & CStr(n) & ".gpj")
    Loop
    folder = fs.BuildPath(fs.GetSpecialFolder(2).Path, fs.GetTempName)
    fs.CreateFolder folder
    Set src = fs.OpenTextFile(sourcePath, 1)
    n = 0
    Do Until src.AtEndOfStream
        inputRow = src.ReadLine
        If inputRow = "'#worksheet" Then
            n = n + 1
            sheetFile = fs.BuildPath(folder, CStr(n) & ".csv")
            Set csv = fs.CreateTextFile(sheetFile, False)
            csv.WriteLine "X,Y"
        ElseIf Left(inputRow, 2) = "'|" Then
            csv.WriteLine Replace(Mid(inputRow, 3), ";", vbCrLf)
        ElseIf inputRow = "'#end" Then
            csv.Close
        End If
    Loop
    src.Close
    On Error Resume Next
    Set app = GetObject(, "Grapher.Application")
    Err.Clear
    On Error GoTo ExportFailed
    If app Is Nothing Then Set app = CreateObject("Grapher.Application")
    app.Visible = True
    Set doc = app.Documents.Add()
    stage = "Page 1, plot 1, worksheet 1"
    sheetFile = fs.BuildPath(folder, "1.csv")
    Set graph = doc.Shapes.AddLinePlotGraph(sheetFile,1,2)
    Set curve = graph.Plots.Item(graph.Plots.Count)
    curve.SetPlotType 28
    Set curve = graph.Plots.Item(graph.Plots.Count)
    curve.Symbol.Color = RGB(91,76,179)
    curve.Symbol.Size = 0.07291666666666667
    curve.Symbol.Set = "GSI Default Symbols"
    curve.Symbol.Index = 12
    stage = "Page 1, legend"
    Set sizeLegend = graph.AddLegend(False)
    Set curve = graph.Plots.Item(1)
    Call sizeLegend.AddEntry(curve.Name)
    stage = "Page 1, name plot 1"
    Set curve = graph.Plots.Item(1)
    labelText = ""
    labelText = labelText & Text16("00440065006d006f")
    curve.Name = labelText
    stage = "Page 1, link legend entries"
    For entry = 1 To sizeLegend.EntryCount
        Call sizeLegend.EntryLinked(CInt(entry), True)
    Next entry
    stage = "Page 1, axes xaxis"
    labelText = ""
    labelText = labelText & Text16("0058")
    graph.Axes.Item(1).Title.Text = labelText
    graph.Axes.Item(1).AScale = 2
    graph.Axes.Item(1).AutoMin = False
    graph.Axes.Item(1).AutoMax = False
    If 8 >= graph.Axes.Item(1).Max Then graph.Axes.Item(1).Max = 120
    graph.Axes.Item(1).Min = 8
    graph.Axes.Item(1).Max = 120
    labelText = ""
    labelText = labelText & Text16("0059")
    graph.Axes.Item(2).Title.Text = labelText
    graph.Axes.Item(2).AScale = 2
    graph.Axes.Item(2).AutoMin = False
    graph.Axes.Item(2).AutoMax = False
    If 5 >= graph.Axes.Item(2).Max Then graph.Axes.Item(2).Max = 1200
    graph.Axes.Item(2).Min = 5
    graph.Axes.Item(2).Max = 1200
    labelText = ""
    labelText = labelText & Text16("00440065006d006f0020002800730079006e007400680065007400690063002000640061007400610029")
    graph.Title.Text = labelText
    graph.Axes.Item(1).Length = 6.5
    graph.Left = 0.5
    graph.Top = 9.5

    stage = "Save project"
    doc.SaveAs target, 2
    doc.Activate
    On Error Resume Next
    fs.DeleteFolder folder
    If Err.Number <> 0 Then
        MsgBox target & vbCrLf & "Temporary worksheets: " & folder, 64, "Grapher project saved"
    Else
        MsgBox target, 64, "Grapher project saved"
    End If
    Exit Sub
ExportFailed:
    MsgBox stage & vbCrLf & CStr(Err.Number) & "  " & Err.Description, 16, "MBS Grapher export"
End Sub

Function Text16(ByVal encoded As String) As String
    Dim i As Long, value As Long, s As String
    For i = 1 To Len(encoded) Step 4
        value = CLng("&H" & Mid(encoded, i, 4))
        s = s & ChrW(value)
    Next
    Text16 = s
End Function
'#worksheet
'|10,10;20,40;30,90;40,160;50,250;60,360;70,490;80,640;90,810;100,1000
'#end
