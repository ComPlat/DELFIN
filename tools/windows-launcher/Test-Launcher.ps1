#requires -Version 5.1
[CmdletBinding()]
param([switch]$SkipOpenSSHCheck)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
foreach ($name in @('DELFIN.ps1','Install.ps1','Uninstall.ps1','Test-Launcher.ps1')) {
    $tokens = $null
    $parseErrors = $null
    [void][Management.Automation.Language.Parser]::ParseFile((Join-Path $PSScriptRoot $name),[ref]$tokens,[ref]$parseErrors)
    if ($parseErrors.Count -gt 0) { throw ($parseErrors | Out-String) }
}
foreach ($name in @('Install.cmd','Update.cmd','Uninstall.cmd','remote_launcher.py','remote_bootstrap.sh','README.md','DELFIN_logo.png','DELFIN.ico')) {
    if (-not (Test-Path -LiteralPath (Join-Path $PSScriptRoot $name))) { throw "Missing file: $name" }
}
if (-not $SkipOpenSSHCheck -and -not (Test-Path "$env:SystemRoot\System32\OpenSSH\ssh.exe")) { throw 'Windows OpenSSH Client is missing.' }
# Load only pure validation functions: no GUI, network, subprocess, or profile writes.
. (Join-Path $PSScriptRoot 'DELFIN.ps1') -Mode Validate
function Assert-That([bool]$condition, [string]$message) { if (-not $condition) { throw $message } }
function Assert-Rejected([scriptblock]$action) {
    $rejected = $false
    try { & $action | Out-Null } catch { $rejected = $true }
    Assert-That $rejected 'Unsafe input was accepted.'
}
$legacy = Normalize-Profile ([pscustomobject]@{ Id=[guid]::NewGuid().ToString(); Target='alice@login.example.org' })
Assert-That ($legacy.KeepSession -and -not $legacy.OpenWorkingTerminal) 'Legacy connections must get explicit session defaults (keep on, no working shell).'
Assert-That ($legacy.Directory -eq '' -and $legacy.Executable -eq '' -and $legacy.Port -eq 0) 'Older connections must receive optional defaults.'
Check-Profile $legacy
# Verify PowerShell 5.1 JSON arrays are enumerated into profiles, not normalized as one object.
$originalProfilesFile = $profilesFile
$roundTripFile = [IO.Path]::GetTempFileName()
try {
    $profilesFile = $roundTripFile
    ConvertTo-Json -InputObject @($legacy) | Set-Content -LiteralPath $profilesFile -Encoding UTF8
    $firstLoad = @(Read-Profiles)
    $secondLoad = @(Read-Profiles)
    Assert-That ($firstLoad.Count -eq 1 -and $firstLoad[0].Id -eq $legacy.Id -and $secondLoad[0].Id -eq $legacy.Id) 'Saved connection IDs must survive JSON array loading.'
    Assert-That ($firstLoad[0].Target -eq $legacy.Target) 'Saved SSH destination must survive JSON loading.'
} finally {
    $profilesFile = $originalProfilesFile
    Remove-Item -LiteralPath $roundTripFile -Force
}
$testProfile = [pscustomobject]@{ Id=[guid]::NewGuid().ToString(); Name='Cluster'; Target='alice@login.example.org'; Directory='/home/alice/project space'; Executable='/home/alice/env/bin/delfin-voila'; Port=8866 }
Check-Profile $testProfile
foreach ($bad in @('-oProxyCommand=bad','alice@host;bad','host with space',"host`ncommand")) {
    $testProfile.Target=$bad
    Assert-Rejected { Check-Profile $testProfile }
}
$testProfile.Target='cluster'
foreach ($bad in @('/home/a;command',"/home/a'command",'C:\Users\alice','/home/a|command')) {
    $testProfile.Directory=$bad
    Assert-Rejected { Check-Profile $testProfile }
}
foreach ($valid in @('relative/path','../repo','~/repo','/home/alice/projects','"/home/alice/projects"')) { $testProfile.Directory=$valid; Check-Profile $testProfile }
$testProfile.Directory='/home/alice/projects'
$testProfile.Port=80
Assert-Rejected { Check-Profile $testProfile }
$testProfile.Port=0
$testProfile.Directory=''
$testProfile.Executable=''
Check-Profile $testProfile
Assert-That ((Shell-Quote '/home/alice/project space') -eq "'/home/alice/project space'") 'Shell path was not quoted correctly.'
foreach ($kind in @('Dashboard','Terminal')) {
    $options=@(Get-SSHOptions $kind 8866)
    foreach ($required in @('StrictHostKeyChecking=ask','ForwardAgent=no','ForwardX11=no','PermitLocalCommand=no','ControlMaster=no','ControlPath=none')) {
        Assert-That ($options -contains $required) "Missing SSH protection: $required"
    }
    for ($i=0; $i -lt $options.Count; $i++) {
        if ($options[$i] -eq '-o') { Assert-That ($i+1 -lt $options.Count -and $options[$i+1].Contains('=')) 'Missing SSH option value.' }
    }
    Assert-That ($options -contains 'ClearAllForwardings=yes' -and $options -notcontains '-L') 'Connections without a tunnel must not inherit forwarding settings.'
    Assert-That ($options[0] -eq '-tt') 'SSH sessions need a terminal.'
}
foreach ($kind in @('Copy')) {
    $options=@(Get-SSHOptions $kind)
    foreach ($required in @('StrictHostKeyChecking=ask','ForwardAgent=no','ForwardX11=no','ClearAllForwardings=yes','PermitLocalCommand=no','ControlMaster=no','ControlPath=none')) {
        Assert-That ($options -contains $required) "Missing SSH protection for ${kind}: $required"
    }
    Assert-That ($options -notcontains '-tt' -and $options -notcontains '-L') "$kind must not ask for a terminal or a tunnel."
}
Assert-That ((@(Get-SSHOptions 'Copy')) -notcontains '-T') 'scp (the update download) reads -T differently; the Copy options must not carry it.'
# The server half travels as two plain files into a content-addressed folder.
$version = Get-ScriptVersion
Assert-That ($version.Folder -match '^\.delfin-launcher/[a-f0-9]{32}$') 'Script folder must be named by the scripts digests, directly in the home folder.'
$expectedBootstrap = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $PSScriptRoot 'remote_bootstrap.sh')).Hash.ToLowerInvariant()
Assert-That ($version.Bootstrap -eq $expectedBootstrap -and $version.Folder.EndsWith($expectedBootstrap.Substring(0,16) + $version.Launcher.Substring(0,16))) 'Script version must come from both files.'
$check = Get-ScriptCheckCommand $version
Assert-That ($check.StartsWith("bash -c 'umask 077") -and $check.EndsWith(' delfin ' + $version.Folder + ' ' + $version.Bootstrap + ' ' + $version.Launcher)) 'Script check must pass the folder and digests as arguments.'
Assert-That (-not $check.Contains('"')) 'Script check must not contain double quotes.'
$commandProfile = Normalize-Profile $testProfile
$remote = Get-RemoteCommand $commandProfile 'dashboard' '' '' $version
Assert-That ($remote.StartsWith($check + " && bash -ilc '. ~/" + $version.Folder + "/remote_bootstrap.sh' delfin 0 ")) 'One connection: the script check, then the login shell on the copied bootstrap.'
Assert-That ($check.Contains('echo DELFIN_SCRIPTS_MISSING; exit 10')) 'A missing copy must be reported by marker and exit code 10.'
Assert-That ($remote.Contains("'~/" + $version.Folder + "/remote_launcher.py' 'dashboard'")) 'The bootstrap must get the path of the copied launcher.'
Assert-That (-not $remote.Contains('"') -and -not $remote.Contains('base64') -and -not $remote.Contains('eval')) 'The remote command must carry paths and data only.'
Assert-Rejected { Get-RemoteCommand $commandProfile 'dashboard' '' '' ([pscustomobject]@{ Folder='.delfin-launcher/../../x' }) }
# The copy: one ssh login, the scripts on its standard input, bare words only.
$install = Get-ScriptInstallCommand $version 1234
Assert-That ($install.StartsWith("bash -c 'umask 077") -and $install.EndsWith(' delfin ' + $version.Folder + ' ' + $version.Bootstrap + ' ' + $version.Launcher + ' 1234')) 'The copy must pass the folder, digests and size as arguments.'
Assert-That (-not $install.Contains('"') -and -not $install.Contains('scp')) 'The copy must carry no double quotes and use no scp.'
Assert-Rejected { Get-ScriptInstallCommand ([pscustomobject]@{ Folder='.delfin-launcher/../../x' }) 1234 }
Assert-Rejected { Get-ScriptInstallCommand $version 0 }

$tunnelOptions = @(Get-SSHOptions 'Terminal' 8870 9000)
Assert-That ($tunnelOptions -contains '127.0.0.1:8870:127.0.0.1:9000' -and $tunnelOptions -contains 'ExitOnForwardFailure=yes') 'Local and remote tunnel ports must be independent.'
$occupied = [Net.Sockets.TcpListener]::new([Net.IPAddress]::Loopback,0)
try {
    $occupied.Start()
    $usedPort=([Net.IPEndPoint]$occupied.LocalEndpoint).Port
    $freePort=Get-FreeLocalPort $usedPort
    Assert-That ($freePort -ne $usedPort -and $freePort -ge 1024) 'Local port discovery must skip occupied ports.'
} finally { $occupied.Stop() }

$socketOptions = @(Get-SSHOptions 'Dashboard' 8870 0 '/tmp/delfin-win-tunnel-00000000-0000-0000-0000-000000000000/dashboard.sock')
Assert-That ($socketOptions -contains '127.0.0.1:8870:/tmp/delfin-win-tunnel-00000000-0000-0000-0000-000000000000/dashboard.sock') 'The dashboard must carry its own private tunnel without a second login.'
function Encode-Url([string]$url) { return [Convert]::ToBase64String([Text.Encoding]::UTF8.GetBytes($url)) }
$valid='http://127.0.0.1:8866/voila/render/dashboard.ipynb?token=' + ('a' * 43)
Assert-That ((Get-BrowserUrl (Encode-Url $valid) 8866) -eq $valid) 'Local token URL must be accepted.'
foreach ($bad in @($valid.Replace('127.0.0.1','evil.example'), $valid.Replace('8866','9000'), $valid.Replace('http:','file:'), $valid.Replace('/voila/render/','/api/'), $valid.Replace('127.0.0.1','user@127.0.0.1'), ($valid+'#fragment'), ($valid+'&extra=bad'))) {
    Assert-Rejected { Get-BrowserUrl (Encode-Url $bad) 8866 }
}
Add-Type -AssemblyName System.Drawing
$icon=New-Object Drawing.Icon((Join-Path $PSScriptRoot 'DELFIN.ico'))
$icon.Dispose()
# An update is taken only when it is the published package, and is checked
# and run in a folder no other account can write to. No network here.
$updateTest = Join-Path ([IO.Path]::GetTempPath()) ('delfin-update-test-' + [guid]::NewGuid().ToString())
New-PrivateFolder $updateTest
try {
    $sample = Join-Path $updateTest 'package.zip'
    [IO.File]::WriteAllText($sample, "hello`n")
    # git hash-object of "hello\n".
    Assert-That ((Get-GitBlobId $sample) -ceq 'ce013625030ba8dba906f756967f9e9ca394464a') 'The package id must be the one git computes.'
    Assert-PublishedPackage $sample 'ce013625030ba8dba906f756967f9e9ca394464a'
    foreach ($id in @(('0' * 40), '', 'CE013625030BA8DBA906F756967F9E9CA394464A')) { Assert-Rejected { Assert-PublishedPackage $sample $id } }
    [IO.File]::WriteAllText($sample, "hellO`n")
    Assert-Rejected { Assert-PublishedPackage $sample 'ce013625030ba8dba906f756967f9e9ca394464a' }
    $self = [Security.Principal.WindowsIdentity]::GetCurrent().User
    foreach ($rules in @([IO.Directory]::GetAccessControl($updateTest), [IO.File]::GetAccessControl($sample))) {
        $foreign = @($rules.GetAccessRules($true, $true, [Security.Principal.SecurityIdentifier]) | Where-Object { $_.IdentityReference -ne $self })
        Assert-That ($foreign.Count -eq 0) 'The update folder and its files must be open to this user only.'
    }
    Assert-Rejected { New-PrivateFolder $updateTest }
} finally { Remove-Item -LiteralPath $updateTest -Recurse -Force }
# The login key in the PC's key store: not exportable, and the agent beside
# ssh signs an SSH login with it and nothing else. A key of its own name, so
# the user's real one is never touched.
$keyTest = Join-Path ([IO.Path]::GetTempPath()) ('delfin-key-test-' + [guid]::NewGuid().ToString())
$keyTestName = 'delfin-test-' + [guid]::NewGuid().ToString()
$bigEndian = { param([int]$n) $b = [BitConverter]::GetBytes($n); [Array]::Reverse($b); ,$b }
New-PrivateFolder $keyTest
try {
    $first = Get-ChipKey $keyTestName (Join-Path $keyTest 'login-key.pub')
    Assert-That ($null -ne $first) 'The key made on the first call must be usable at once.'
    $again = Get-ChipKey $keyTestName (Join-Path $keyTest 'login-key.pub')
    Assert-That ($first.Public -ceq $again.Public) 'The key must stay the same from start to start.'
    Assert-That ($first.Public -match '^ecdsa-sha2-nistp256 [A-Za-z0-9+/]+={0,2} [A-Za-z0-9@._-]{1,64}$') 'The server must accept the public key line.'
    $stored = [Security.Cryptography.CngKey]::Open($keyTestName, (New-Object Security.Cryptography.CngProvider($first.Provider)))
    Assert-Rejected { $stored.Export([Security.Cryptography.CngKeyBlobFormat]::EccPrivateBlob) }
    Assert-Rejected { $stored.Export([Security.Cryptography.CngKeyBlobFormat]::Pkcs8PrivateBlob) }
    $pipeName = Start-KeyAgent $first
    Assert-That ($pipeName -match '^//\./pipe/delfin-login-[0-9a-f-]{36}$') 'The agent must answer on a pipe of its own.'
    $client = New-Object IO.Pipes.NamedPipeClientStream('.', $pipeName.Substring(9), 'InOut')
    $client.Connect(5000)
    $ask = {
        param([byte[]]$message)
        $frame = [byte[]]((& $bigEndian $message.Length) + $message)
        $client.Write($frame, 0, $frame.Length)
        $reader = New-Object IO.BinaryReader($client)
        $head = $reader.ReadBytes(4)
        ,$reader.ReadBytes(([int]$head[2] * 256) + [int]$head[3])
    }
    $signRequest = { param([byte[]]$blob, [byte[]]$data) ,[byte[]](@([byte]13) + (& $bigEndian $blob.Length) + $blob + (& $bigEndian $data.Length) + $data + @([byte]0, [byte]0, [byte]0, [byte]0)) }
    $listed = & $ask ([byte[]]@([byte]11))
    Assert-That ($listed[0] -eq 12 -and [Convert]::ToBase64String($listed, 9, $first.Blob.Length) -ceq $first.Public.Split(' ')[1]) 'The agent must list this one key.'
    # A login request: session id (32 bytes), byte 50, then the rest.
    $loginData = [byte[]]((& $bigEndian 32) + (1..32) + @(50) + (1..60))
    $signed = & $ask (& $signRequest $first.Blob $loginData)
    Assert-That ($signed[0] -eq 14) 'The agent must sign an SSH login.'
    # byte 14, length, length + algorithm name (19), length, then r and s.
    $at = 5 + 4 + 19 + 4
    $pair = [byte[]]@()
    foreach ($half in 1..2) {
        $size = [int]$signed[$at + 3]
        $number = [byte[]]$signed[($at + 4)..($at + 3 + $size)]
        if ($size -gt 32) { $number = [byte[]]$number[($size - 32)..($size - 1)] }
        if ($number.Length -lt 32) { $number = [byte[]]((New-Object byte[] (32 - $number.Length)) + $number) }
        $pair += $number
        $at += 4 + $size
    }
    $verifier = New-Object Security.Cryptography.ECDsaCng($stored)
    $verifier.HashAlgorithm = [Security.Cryptography.CngAlgorithm]::Sha256
    Assert-That ($verifier.VerifyData($loginData, $pair)) 'The signature must be valid for the login key.'
    $otherData = [byte[]]$loginData.Clone(); $otherData[36] = 51
    $otherBlob = [byte[]]$first.Blob.Clone(); $otherBlob[60] = $otherBlob[60] -bxor 1
    foreach ($refused in @((& $signRequest $first.Blob $otherData), (& $signRequest $otherBlob $loginData), [byte[]]@([byte]17), [byte[]]@([byte]13, [byte]0))) {
        $answer = & $ask ([byte[]]$refused)
        Assert-That ($answer.Length -eq 1 -and $answer[0] -eq 5) 'The agent must refuse everything but a login with this key.'
    }
    $client.Dispose()
} finally {
    foreach ($provider in @((New-Object Security.Cryptography.CngProvider('Microsoft Platform Crypto Provider')), [Security.Cryptography.CngProvider]::MicrosoftSoftwareKeyStorageProvider)) {
        try { if ([Security.Cryptography.CngKey]::Exists($keyTestName, $provider)) { [Security.Cryptography.CngKey]::Open($keyTestName, $provider).Delete() } } catch {}
    }
    Remove-Item -LiteralPath $keyTest -Recurse -Force
}
# The move from the key file: never a step the server did not confirm.
foreach ($step in @(@('',$false,$false,''), @('',$true,$false,'registered'), @('registered',$true,$false,'proven'), @('proven',$true,$false,'proven'), @('proven',$true,$true,'moved'), @('moved',$true,$false,'moved'))) {
    Assert-That ((Get-NextLoginState $step[0] $step[1] $step[2]) -ceq $step[3]) ('Wrong step after "' + $step[0] + '".')
}
Assert-That ((Get-RemoteCommand $commandProfile 'dashboard' '' 'new key' $version 'old key').EndsWith("'new key' 'old key'")) 'The key to drop must follow the key to add.'
Assert-That ((Quote-NativeArgument 'a "b" c') -eq '"a \"b\" c"') 'Native Windows arguments must escape quotation marks.'
Write-Host 'Syntax, connections, SSH options, browser destination and icon checked. Test a real OTP connection separately.'

# Start the actual DELFIN window the way its shortcut does and inspect it.
$guiTestFolder = Join-Path ([IO.Path]::GetTempPath()) ('delfin-gui-test-' + [guid]::NewGuid().ToString())
[void][IO.Directory]::CreateDirectory($guiTestFolder)
try {
    foreach ($name in @('DELFIN.ps1','DELFIN_logo.png','DELFIN.ico')) {
        Copy-Item -LiteralPath (Join-Path $PSScriptRoot $name) -Destination (Join-Path $guiTestFolder $name) -Force
    }
    $powershell = Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe'
    $arguments = '-NoProfile -ExecutionPolicy RemoteSigned -File ' + (Quote-NativeArgument (Join-Path $guiTestFolder 'DELFIN.ps1')) + ' -GuiSmokeTest'
    $guiProbe = Start-Process -FilePath $powershell -ArgumentList $arguments -PassThru
    try {
        if (-not $guiProbe.WaitForExit(30000)) { throw 'Actual DELFIN GUI did not complete its smoke test.' }
        Assert-That ($guiProbe.ExitCode -eq 0) 'Actual DELFIN GUI startup failed.'
        $guiReport = Get-Content -LiteralPath (Join-Path $guiTestFolder 'gui-smoke.json') -Raw | ConvertFrom-Json
        Assert-That ($guiReport.Visible -and $guiReport.ShowInTaskbar -and $guiReport.HasIcon) 'DELFIN GUI must be visible with its icon and taskbar entry enabled.'
        Assert-That ((-not $guiReport.HasOwner) -and $guiReport.TopLevel -and $guiReport.Title -eq 'DELFIN - SSH Dashboard') 'DELFIN GUI must be an independent top-level window.'
    } finally { if (-not $guiProbe.HasExited) { $guiProbe.Kill() }; $guiProbe.Dispose() }
} finally { Remove-Item -LiteralPath $guiTestFolder -Recurse -Force }
