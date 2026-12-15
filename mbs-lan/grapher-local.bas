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
    sourcePath = fs.BuildPath(MacroDir, "EXPORT_NAME.bas")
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
' INSERT_CHARTS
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
