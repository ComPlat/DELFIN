#requires -Version 5.1
# Installs (or updates) the DELFIN app for the current Windows user. No
# administrator rights. The parameters exist for the isolated install test
# (Test-InstallRoundTrip.ps1); a normal install passes none of them.
[CmdletBinding()]
param(
    [string]$Destination = (Join-Path $env:LOCALAPPDATA 'DELFIN Launcher'),
    [string]$Desktop = [Environment]::GetFolderPath('Desktop'),
    [string]$Programs = [Environment]::GetFolderPath('Programs'),
    [string]$RegistryKey = 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Uninstall\DELFINLauncher',
    [string]$SshFolder = (Join-Path $env:USERPROFILE '.ssh'),
    # Where Windows keeps the taskbar's pinned shortcuts.
    [string]$TaskbarPins = (Join-Path $env:APPDATA 'Microsoft\Internet Explorer\Quick Launch\User Pinned\TaskBar'),
    [switch]$CloseRunning,
    # Start the app when done (the app's own Update starts the installer so).
    [switch]$StartAfter
)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$destination = $Destination
if ($destination.Contains('"')) { throw 'Invalid installation path.' }
if (-not $Programs) { throw 'Windows Start Menu Programs folder is unavailable.' }

function Get-RunningApp([string]$folder) {
    # The app's own PowerShell hosts (main window and SSH consoles) run
    # DELFIN.ps1 from the installed folder; earlier versions ran DELFIN.exe.
    $script = (Join-Path $folder 'DELFIN.ps1').ToLowerInvariant()
    $exe = (Join-Path $folder 'DELFIN.exe').ToLowerInvariant()
    @(Get-CimInstance Win32_Process | Where-Object {
        ($_.CommandLine -and $_.CommandLine.ToLowerInvariant().Contains($script)) -or
        ($_.ExecutablePath -and $_.ExecutablePath.ToLowerInvariant() -eq $exe)
    })
}
function Stop-RunningApp($processes) {
    # The app and the ssh/scp it started: closing the app ends its connections
    # just as its own Disconnect does. A kept server session stays on the server.
    $ids = @($processes | ForEach-Object { $_.ProcessId })
    $children = @(Get-CimInstance Win32_Process | Where-Object { $ids -contains $_.ParentProcessId -and $_.Name -match '^(ssh|scp|powershell)\.exe$' })
    foreach ($process in @($children) + @($processes)) {
        try { Stop-Process -Id $process.ProcessId -Force -ErrorAction Stop } catch {}
    }
    Start-Sleep -Milliseconds 500
}

# An update must not replace the files of an app that is running: Windows
# refuses to remove the old DELFIN.exe while it runs, and a half-copied app
# breaks the connection that is open. Ask, and stop before anything changed.
$running = @(Get-RunningApp $destination)
if ($running.Count -gt 0) {
    Write-Host ''
    Write-Host 'DELFIN is open. It has to be closed for the update.' -ForegroundColor Yellow
    Write-Host 'Open connections end; a session kept on the server stays there.'
    $answer = if ($CloseRunning) { 'y' } else { Read-Host 'Close DELFIN now and continue? (y/N)' }
    if ($answer -ne 'y' -and $answer -ne 'Y') { throw 'DELFIN is still open. Close it, then run Install.cmd again.' }
    Stop-RunningApp $running
    if (@(Get-RunningApp $destination).Count -gt 0) { throw 'DELFIN could not be closed. Close its windows, then run Install.cmd again.' }
}

[void][IO.Directory]::CreateDirectory($destination)
foreach ($file in @('Install.cmd','Update.cmd','Uninstall.cmd','DELFIN.ps1','Install.ps1','Uninstall.ps1','remote_launcher.py','remote_bootstrap.sh','Test-Launcher.ps1','README.md','DELFIN_logo.png','DELFIN.ico')) {
    $source = Join-Path $PSScriptRoot $file
    $target = Join-Path $destination $file
    if ([IO.Path]::GetFullPath($source) -ne [IO.Path]::GetFullPath($target)) { Copy-Item -LiteralPath $source -Destination $target -Force }
}
# Files of earlier versions, which compiled a starter program at install time.
foreach ($old in @('DELFIN.exe','Starter.cs','Build-Starter.ps1','Taskbar.cs')) {
    $path = Join-Path $destination $old
    if (Test-Path -LiteralPath $path) { Remove-Item -LiteralPath $path -Force }
}
# Leftovers of connections that ended without cleaning up (a crash, a killed
# window): they only ever mattered while that connection ran.
Get-ChildItem -LiteralPath $destination -Filter 'connection-*' -File -ErrorAction SilentlyContinue | Remove-Item -Force -ErrorAction SilentlyContinue
# A standard Windows shortcut (WScript.Shell) starts Windows PowerShell on the
# installed DELFIN.ps1.
#
# -WindowStyle Hidden, and only here: the app is a window of its own, and the
# PowerShell console hosting it carried nothing a person could read or use.
# Started minimized it was still an empty black entry in the taskbar that
# people took for a second, broken application. A .lnk cannot express
# "hidden" (its WindowStyle is normal/minimized/maximized only), so the
# switch goes on the command line, and WindowStyle 7 stays as what Windows
# falls back to if the switch is ever dropped.
#
# The package otherwise forbids this switch, and the test enforcing that now
# makes this one exception by name: a hidden PowerShell window is a shape
# reputation scanners weigh against a file, and it is the shape malware
# uses. It is accepted for the app's own host process and nowhere else -- not
# for the SSH connection, which stays visible because that is where OpenSSH
# asks for a password.
$app = Join-Path $destination 'DELFIN.ps1'
$shell = New-Object -ComObject WScript.Shell
# BEGIN taskbar identity -- one of the package's two C# blocks (the other is in
# DELFIN.ps1); tests/test_windows_launcher.py allows C# only inside them.
# The app's window names itself with this app ID; a shortcut that carries
# the same ID (System.AppUserModel.ID) is the taskbar button that shows the
# open app. Without it the open window lit up a pinned "Windows PowerShell"
# and the pinned DELFIN stayed dark. One shell32 call that opens a shortcut
# file's properties; nothing else is read or written.
$taskbarIdentity = 'DELFIN.SSHDashboard'
try {
    Add-Type -TypeDefinition @'
using System;
using System.Runtime.InteropServices;
namespace DelfinTaskbar {
    [StructLayout(LayoutKind.Sequential, Pack = 4)]
    public struct PropertyKey { public Guid FormatId; public uint PropertyId; }
    [StructLayout(LayoutKind.Explicit, Size = 16)]
    public struct PropVariant { [FieldOffset(0)] public ushort VarType; [FieldOffset(8)] public IntPtr Value; }
    [ComImport, Guid("886D8EEB-8CF2-4446-8D02-CDBA1DBDCF99"), InterfaceType(ComInterfaceType.InterfaceIsIUnknown)]
    interface IPropertyStore {
        [PreserveSig] int GetCount(out uint count);
        [PreserveSig] int GetAt(uint index, out PropertyKey key);
        [PreserveSig] int GetValue(ref PropertyKey key, out PropVariant value);
        [PreserveSig] int SetValue(ref PropertyKey key, ref PropVariant value);
        [PreserveSig] int Commit();
    }
    public static class Shortcut {
        [DllImport("shell32.dll", CharSet = CharSet.Unicode, PreserveSig = false)]
        static extern void SHGetPropertyStoreFromParsingName(string path, IntPtr bindContext, int flags, ref Guid iid, [MarshalAs(UnmanagedType.Interface)] out IPropertyStore store);
        public static void SetAppId(string path, string appId) {
            Guid iid = typeof(IPropertyStore).GUID;
            IPropertyStore store;
            SHGetPropertyStoreFromParsingName(path, IntPtr.Zero, 2, ref iid, out store);  // GPS_READWRITE
            try {
                PropertyKey key = new PropertyKey { FormatId = new Guid("9F4C2855-9F79-4B39-A8D0-E1D42DE1D5F3"), PropertyId = 5 };
                PropVariant value = new PropVariant { VarType = 31, Value = Marshal.StringToCoTaskMemUni(appId) };  // VT_LPWSTR
                try {
                    Marshal.ThrowExceptionForHR(store.SetValue(ref key, ref value));
                    Marshal.ThrowExceptionForHR(store.Commit());
                } finally { Marshal.FreeCoTaskMem(value.Value); }
            } finally { Marshal.ReleaseComObject(store); }
        }
    }
}
'@
} catch { }
function Set-TaskbarIdentity([string]$path) {
    try { [DelfinTaskbar.Shortcut]::SetAppId($path, $taskbarIdentity) }
    catch { Write-Host ('  Note: the taskbar will show DELFIN under PowerShell (' + $_.Exception.Message + ').') }
}
# END taskbar identity
[void][IO.Directory]::CreateDirectory($Desktop)
$shortcut = $shell.CreateShortcut((Join-Path $Desktop 'DELFIN.lnk'))
$shortcut.TargetPath = "$env:SystemRoot\System32\WindowsPowerShell\v1.0\powershell.exe"
$shortcut.Arguments = '-NoProfile -ExecutionPolicy RemoteSigned -WindowStyle Hidden -File "' + $app + '"'
$shortcut.WorkingDirectory = $destination
$shortcut.WindowStyle = 7
$shortcut.IconLocation = (Join-Path $destination 'DELFIN.ico') + ',0'
$shortcut.Description = 'DELFIN SSH dashboard and terminal'
$shortcut.Save()
Set-TaskbarIdentity (Join-Path $Desktop 'DELFIN.lnk')
[void][IO.Directory]::CreateDirectory($Programs)
Copy-Item -LiteralPath (Join-Path $Desktop 'DELFIN.lnk') -Destination (Join-Path $Programs 'DELFIN.lnk') -Force
# "DELFIN Update" in the Start menu, beside the app: takes the newer app the
# connected server carries (DELFIN.ps1 -Mode Update), checked before it runs.
$updateShortcut = $shell.CreateShortcut((Join-Path $Programs 'DELFIN Update.lnk'))
$updateShortcut.TargetPath = "$env:SystemRoot\System32\WindowsPowerShell\v1.0\powershell.exe"
$updateShortcut.Arguments = '-NoProfile -ExecutionPolicy RemoteSigned -File "' + $app + '" -Mode Update'
$updateShortcut.WorkingDirectory = $destination
$updateShortcut.IconLocation = (Join-Path $destination 'DELFIN.ico') + ',0'
$updateShortcut.Description = 'Update the DELFIN app from the connected server'
$updateShortcut.Save()
# DELFIN pinned to the taskbar earlier: the pin is a copy of the shortcut
# from before, without the app ID. Only a pin that starts this app.
$pinned = Join-Path $TaskbarPins 'DELFIN.lnk'
if (Test-Path -LiteralPath $pinned) {
    $pin = $shell.CreateShortcut($pinned)
    if ($pin.TargetPath -like '*\WindowsPowerShell\v1.0\powershell.exe' -and $pin.Arguments.Contains('"' + $app + '"')) {
        Set-TaskbarIdentity $pinned
    }
}

# Windows Settings > Apps > Installed apps. Uninstall there opens the same
# Uninstall.cmd as a double-click: one question, a result that stays on
# screen, and the choice to keep the saved connections.
[void](New-Item -Path $RegistryKey -Force)
$uninstall = '"' + "$env:SystemRoot\System32\cmd.exe" + '" /c "' + (Join-Path $destination 'Uninstall.cmd') + '"'
$sizeKb = [int](((Get-ChildItem -LiteralPath $destination -File | Measure-Object -Property Length -Sum).Sum) / 1KB)
$registration = @{ DisplayName='DELFIN SSH Launcher'; DisplayVersion='0.7.0'; Publisher='DELFIN'; InstallLocation=$destination; DisplayIcon=(Join-Path $destination 'DELFIN.ico'); UninstallString=$uninstall }
foreach ($entry in $registration.GetEnumerator()) {
    [void](New-ItemProperty -LiteralPath $RegistryKey -Name $entry.Key -Value $entry.Value -PropertyType String -Force)
}
foreach ($entry in @{ NoModify=1; NoRepair=1; EstimatedSize=$sizeKb }.GetEnumerator()) {
    [void](New-ItemProperty -LiteralPath $RegistryKey -Name $entry.Key -Value $entry.Value -PropertyType DWord -Force)
}

# An invitation (delfin-people --invite on the server) travels in the package
# as invite.json and invite_key. It becomes the first saved connection, the
# server's host keys go into known_hosts (so the first login asks no
# fingerprint question), and the invitation key is kept for the app's first
# Start, which registers this PC's own key with it and then deletes it.
$invited = $null
$inviteFile = Join-Path $PSScriptRoot 'invite.json'
$inviteKey = Join-Path $PSScriptRoot 'invite_key'
# Update.cmd sets DELFIN_SKIP_INVITATION: the PC is set up already, and an
# invitation that was used once would only be offered to the server again.
if ($env:DELFIN_SKIP_INVITATION -eq '1' -and (Test-Path -LiteralPath $inviteFile)) { Write-Host '  Update: the invitation in this package is left alone (this PC is set up already).' }
elseif ((Test-Path -LiteralPath $inviteFile) -and (Test-Path -LiteralPath $inviteKey)) {
    $invite = Get-Content -LiteralPath $inviteFile -Raw | ConvertFrom-Json
    $target = [string]$invite.target
    if ($target -notmatch '^[a-z_][a-z0-9_-]{0,31}@[A-Za-z0-9][A-Za-z0-9.-]{0,200}$') { throw 'The invitation names no valid server.' }
    $hostKeys = @($invite.host_keys | ForEach-Object { [string]$_ })
    if ($hostKeys.Count -eq 0 -or @($hostKeys | Where-Object { $_ -notmatch '^(ssh-ed25519|ecdsa-sha2-nistp(256|384|521)|ssh-rsa) [A-Za-z0-9+/]+={0,2}$' }).Count -gt 0) { throw 'The invitation carries no valid server key.' }
    $keyText = Get-Content -LiteralPath $inviteKey -Raw
    if (-not $keyText.StartsWith('-----BEGIN OPENSSH ' + 'PRIVATE KEY-----')) { throw 'The invitation key is not readable.' }
    $profilesFile = Join-Path $destination 'profiles.json'
    $profiles = @()
    if (Test-Path -LiteralPath $profilesFile) { $profiles = @(Get-Content -LiteralPath $profilesFile -Raw | ConvertFrom-Json | ForEach-Object { $_ } | Where-Object { $null -ne $_ }) }
    $existing = @($profiles | Where-Object { [string]$_.Target -eq $target })
    if ($existing.Count -gt 0) {
        $profileId = [string]$existing[0].Id
        $existing[0] | Add-Member -NotePropertyName RememberLogin -NotePropertyValue $true -Force
        $profiles = @($existing[0]) + @($profiles | Where-Object { [string]$_.Target -ne $target })
    } else {
        $profileId = [guid]::NewGuid().ToString()
        $profiles = @([pscustomobject]@{ Id=$profileId; Name=$target; Target=$target; Directory=''; Executable=''; Port=0; KeepSession=$true; OpenWorkingTerminal=$false; RememberLogin=$true }) + $profiles
    }
    ConvertTo-Json -InputObject @($profiles) -Depth 3 | Set-Content -LiteralPath $profilesFile -Encoding UTF8
    [void][IO.Directory]::CreateDirectory($SshFolder)
    $knownHosts = Join-Path $SshFolder 'known_hosts'
    $known = if (Test-Path -LiteralPath $knownHosts) { @(Get-Content -LiteralPath $knownHosts) } else { @() }
    $serverName = $target.Split('@')[1]
    foreach ($hostKey in $hostKeys) {
        $entry = $serverName + ' ' + $hostKey
        if ($known -notcontains $entry) { Add-Content -LiteralPath $knownHosts -Value $entry -Encoding ASCII }
    }
    $keptKey = Join-Path $destination ('invite-' + $profileId + '.key')
    if (Test-Path -LiteralPath $keptKey) { Remove-Item -LiteralPath $keptKey -Force }
    Copy-Item -LiteralPath $inviteKey -Destination $keptKey
    # Windows OpenSSH ignores a private key that anyone but its owner (and
    # SYSTEM / Administrators) may read -- "UNPROTECTED PRIVATE KEY FILE" --
    # and a copied file inherits whatever its folder grants. Measured: an
    # inherited extra entry made the invitation unusable. Owner only.
    $me = [Security.Principal.WindowsIdentity]::GetCurrent().User
    $acl = New-Object Security.AccessControl.FileSecurity
    $acl.SetAccessRuleProtection($true, $false)
    $acl.AddAccessRule((New-Object Security.AccessControl.FileSystemAccessRule($me, 'FullControl', 'Allow')))
    # Not Set-Acl: in Windows PowerShell 5.1 it also writes the audit list,
    # which needs administrator rights. This writes the access list only.
    [IO.File]::SetAccessControl($keptKey, $acl)
    $invited = $target
}

Write-Host ''
Write-Host 'DELFIN is installed.' -ForegroundColor Green
if ($invited) { Write-Host "  Your connection to $invited is set up. Start DELFIN and press Connect: no password is needed." -ForegroundColor Green }
Write-Host '  Start it: the DELFIN icon on your desktop, or DELFIN in the Start menu.'
Write-Host '  Taskbar:  right-click DELFIN in Start, then Pin to taskbar (under More on some Windows versions).'
Write-Host '  Remove:   Windows Settings > Apps > Installed apps > DELFIN SSH Launcher.'
Write-Host '  Update:   "DELFIN Update" in the Start menu, or Update in the app. Saved connections are kept.'
if ($StartAfter) {
    # Through the Start-menu shortcut just written: the one way the app is started.
    Start-Process -FilePath (Join-Path $Programs 'DELFIN.lnk')
    Write-Host '  DELFIN is starting again.' -ForegroundColor Green
    Start-Sleep -Seconds 3
}
