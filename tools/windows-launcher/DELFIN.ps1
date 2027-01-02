#requires -Version 5.1
[CmdletBinding()]
param([ValidateSet('App','Dashboard','Terminal','Claude','Update','StopDashboard','StopAgents','Validate')][string]$Mode = 'App', [string]$ProfileId, [int]$LocalPort = 0, [int]$RemotePort = 0, [string]$ConnectionId, [switch]$GuiSmokeTest)
Set-StrictMode -Version Latest
$ErrorActionPreference = 'Stop'
$store = Join-Path $env:LOCALAPPDATA 'DELFIN Launcher'
$profilesFile = Join-Path $store 'profiles.json'

function Normalize-Profile($value) {
    $defaults = [ordered]@{ Id=[guid]::NewGuid().ToString(); Name=''; Target=''; Directory=''; Executable=''; Port=0; KeepSession=$true; OpenWorkingTerminal=$false; RememberLogin=$true }
    foreach ($key in @($defaults.Keys)) {
        $property = $value.PSObject.Properties[$key]
        if ($null -ne $property -and $null -ne $property.Value) { $defaults[$key] = $property.Value }
    }
    if (-not $defaults.Name) { $defaults.Name = $defaults.Target }
    return [pscustomobject]$defaults
}
function Read-Profiles {
    if (Test-Path $profilesFile) {
        $loaded = Get-Content -LiteralPath $profilesFile -Raw | ConvertFrom-Json
        foreach ($value in $loaded) { if ($null -ne $value) { Normalize-Profile $value } }
    }
}
function Check-Profile($p) {
    if ($p.Id -notmatch '^[a-fA-F0-9]{8}-[a-fA-F0-9]{4}-[a-fA-F0-9]{4}-[a-fA-F0-9]{4}-[a-fA-F0-9]{12}$') { throw 'Invalid connection ID.' }
    if ($p.Target -notmatch '^[a-zA-Z0-9][a-zA-Z0-9_.@-]{0,200}$') { throw 'Enter an SSH alias or user@hostname (no options).' }
    foreach ($field in @('Directory','Executable')) {
        $path = ([string]$p.$field).Trim()
        if ($path.Length -ge 2 -and (($path.StartsWith('"') -and $path.EndsWith('"')) -or ($path.StartsWith("'") -and $path.EndsWith("'")))) { $path = $path.Substring(1,$path.Length-2).Trim() }
        $label = if ($field -eq 'Directory') { 'Working directory' } else { 'DELFIN location' }
        if ($path -and $path -notmatch '^(~(/.*)?|[\p{L}\p{N}_./ -]+)$') { throw "$label must be a Linux path, not a Windows path or command. Leave it empty for automatic discovery, or use /path, ~/path, or a relative path." }
        $p.$field = $path
    }
    if ([int]$p.Port -ne 0 -and ([int]$p.Port -lt 1024 -or [int]$p.Port -gt 65535)) { throw 'Starting port must be 0 (automatic) or between 1024 and 65535.' }
}
function Shell-Quote([string]$value) {
    # POSIX single-quote escaping, without double quotes in the native Windows argument.
    return "'" + $value.Replace("'", "'\''") + "'"
}
function Quote-NativeArgument([string]$value) {
    $escaped = [regex]::Replace($value,'(\\*)"','$1$1\"')
    $escaped = [regex]::Replace($escaped,'(\\+)$','$1$1')
    return '"' + $escaped + '"'
}
function Get-PersonName {
    # Who sits at this Windows account. A server that runs several people on one
    # account (remote_bootstrap.sh, ~/.config/delfin/launcher-people.conf) gives
    # each a home of their own; every other server ignores it.
    $name = [regex]::Replace(([string]$env:USERNAME).ToLowerInvariant(), '[^a-z0-9_-]', '-').Trim('-')
    if ($name.Length -gt 32) { $name = $name.Substring(0, 32).TrimEnd('-') }
    return $name
}
function Get-LoginKey([bool]$make = $true) {
    # The login key as a file: one ed25519 key per Windows user, without a
    # passphrase, protected by the Windows account. Used where Get-ChipKey
    # finds no key store, and by servers that do not know the chip's key yet.
    # remote_bootstrap.sh adds its public
    # half to the server on the first (password) login. $null when OpenSSH's
    # ssh-keygen is missing or the key cannot be made: the login stays as is.
    $folder = Join-Path $env:USERPROFILE '.ssh'
    $key = Join-Path $folder 'delfin_launcher_ed25519'
    if (-not (Test-Path -LiteralPath $key)) {
        $keygen = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh-keygen.exe'
        if (-not $make -or -not (Test-Path -LiteralPath $keygen)) { return $null }
        [void][IO.Directory]::CreateDirectory($folder)
        $info = New-Object Diagnostics.ProcessStartInfo
        $info.FileName = $keygen
        $info.Arguments = (@('-q','-t','ed25519','-N','','-C',('delfin-launcher-' + (Get-PersonName)),'-f',$key) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
        $info.UseShellExecute = $false
        $made = [Diagnostics.Process]::Start($info)
        $made.WaitForExit()
        if ($made.ExitCode -ne 0) { return $null }
        # Said where it happens: this key is a file, not held by a key store.
        Write-Host ('The login key of this PC is kept as a file without a passphrase (' + $key + '): no key store of this PC could hold it.') -ForegroundColor Yellow
    }
    $public = $key + '.pub'
    if (-not (Test-Path -LiteralPath $public)) { return $null }
    $line = (Get-Content -LiteralPath $public -Raw).Trim()
    if ($line -notmatch '^ssh-ed25519 [A-Za-z0-9+/]+={0,2}( [A-Za-z0-9@._-]{1,64})?$') { return $null }
    return [pscustomobject]@{ Key=$key; Public=$line }
}
function Get-ChipKey([string]$name = 'DELFIN Launcher login key', [string]$publicFile = (Join-Path $store 'login-key.pub')) {
    # Remember login: an ECDSA P-256 key made inside this PC's security chip
    # (TPM), marked not exportable. There is no key file to copy: a login
    # needs this PC and this Windows user. Where the chip offers no such key,
    # Windows' own key store holds it, not exportable and encrypted for the
    # user; that keeps a copied file useless but is not hardware. $null when
    # neither works: the key file (Get-LoginKey) stays in use.
    $chip = New-Object Security.Cryptography.CngProvider('Microsoft Platform Crypto Provider')
    $software = [Security.Cryptography.CngProvider]::MicrosoftSoftwareKeyStorageProvider
    $key = $null
    foreach ($provider in @($chip, $software)) {
        try { if ([Security.Cryptography.CngKey]::Exists($name, $provider)) { $key = [Security.Cryptography.CngKey]::Open($name, $provider); break } } catch {}
    }
    if ($null -eq $key) {
        # A chip that does not answer right now must not lead to a second key
        # that no server knows: the key store is only for a PC without one.
        $providers = if (Test-Path -LiteralPath $publicFile) { @($chip) } else { @($chip, $software) }
        foreach ($provider in $providers) {
            try {
                $wanted = New-Object Security.Cryptography.CngKeyCreationParameters
                $wanted.Provider = $provider
                $wanted.ExportPolicy = [Security.Cryptography.CngExportPolicies]::None
                $wanted.KeyUsage = [Security.Cryptography.CngKeyUsages]::Signing
                # Opened again: a chip's key just made still says size 0.
                [Security.Cryptography.CngKey]::Create([Security.Cryptography.CngAlgorithm]::ECDsaP256, $name, $wanted).Dispose()
                $key = [Security.Cryptography.CngKey]::Open($name, $provider)
                break
            } catch { $key = $null }
        }
    }
    if ($null -eq $key) { return $null }
    try {
        if ($key.ExportPolicy -ne [Security.Cryptography.CngExportPolicies]::None -or $key.KeySize -ne 256) { return $null }
        # BCRYPT_ECCKEY_BLOB: 4 bytes magic, 4 bytes size, X, Y.
        $point = [byte[]](@([byte]4) + $key.Export([Security.Cryptography.CngKeyBlobFormat]::EccPublicBlob)[8..71])
        $blob = [byte[]]@()
        foreach ($part in @([Text.Encoding]::ASCII.GetBytes('ecdsa-sha2-nistp256'), [Text.Encoding]::ASCII.GetBytes('nistp256'), $point)) {
            $blob += [byte[]](0, 0, 0, $part.Length) + $part
        }
        $provider = $key.Provider.Provider
    } finally { $key.Dispose() }
    $line = 'ecdsa-sha2-nistp256 ' + [Convert]::ToBase64String($blob) + ' delfin-launcher-' + (Get-PersonName)
    [void][IO.Directory]::CreateDirectory([IO.Path]::GetDirectoryName($publicFile))
    [IO.File]::WriteAllText($publicFile, $line + "`n")
    return [pscustomobject]@{ Name=$name; Provider=$provider; Blob=$blob; Public=$line; PublicFile=$publicFile; InChip=($provider -eq $chip.Provider) }
}
# Answers OpenSSH's agent questions (list keys, sign a login) for the one key
# above, on a named pipe only this Windows user can open. It runs in this
# process, beside the ssh it serves, and ends with it. It signs nothing but
# an SSH login request (RFC 4252, section 7).
$script:KeyAgent = {
    param([string]$pipeName, [string]$keyName, [string]$providerName, [byte[]]$blob, $ready)
    $ErrorActionPreference = 'Stop'
    function Read-Bytes($stream, [int]$count) {
        $buffer = New-Object byte[] $count
        $have = 0
        while ($have -lt $count) {
            # Waiting in short steps, here and for the connection: a blocked
            # call would keep this process open after its work is done.
            $reading = $stream.ReadAsync($buffer, $have, $count - $have)
            while (-not $reading.Wait(100)) {}
            if ($reading.Result -eq 0) { return $null }
            $have += $reading.Result
        }
        return ,$buffer
    }
    function Get-Number([byte[]]$bytes, [int]$at) {
        # [int] first: Windows PowerShell shifts a byte within a byte.
        return ([int]$bytes[$at] * 16777216) + ([int]$bytes[$at+1] * 65536) + ([int]$bytes[$at+2] * 256) + [int]$bytes[$at+3]
    }
    function Add-Length([byte[]]$bytes) {
        $size = [BitConverter]::GetBytes([int]$bytes.Length)
        [Array]::Reverse($size)
        return ,[byte[]]($size + $bytes)
    }
    function Get-Mpint([byte[]]$bytes) {
        $first = 0
        while ($first -lt $bytes.Length - 1 -and $bytes[$first] -eq 0) { $first++ }
        $number = [byte[]]$bytes[$first..($bytes.Length - 1)]
        if ($number[0] -ge 128) { $number = [byte[]](@([byte]0) + $number) }
        return ,(Add-Length $number)
    }
    function Get-Answer([byte[]]$message, $signer, [byte[]]$blob) {
        $failure = [byte[]]@([byte]5)
        if ($message[0] -eq 11) { return ,[byte[]](@([byte]12, [byte]0, [byte]0, [byte]0, [byte]1) + (Add-Length $blob) + (Add-Length ([Text.Encoding]::ASCII.GetBytes('DELFIN')))) }
        if ($message[0] -ne 13 -or $message.Length -lt 9 + $blob.Length) { return ,$failure }
        if ((Get-Number $message 1) -ne $blob.Length) { return ,$failure }
        for ($i = 0; $i -lt $blob.Length; $i++) { if ($message[5 + $i] -ne $blob[$i]) { return ,$failure } }
        $at = 5 + $blob.Length
        $size = Get-Number $message $at
        if ($size -lt 64 -or $at + 4 + $size -gt $message.Length) { return ,$failure }
        $data = New-Object byte[] $size
        [Array]::Copy($message, $at + 4, $data, 0, $size)
        # string session id, then byte 50 (SSH_MSG_USERAUTH_REQUEST).
        $session = Get-Number $data 0
        if ($session -lt 16 -or $session -gt 64 -or $data[4 + $session] -ne 50) { return ,$failure }
        $pair = $signer.SignData($data)
        $signature = [byte[]]((Get-Mpint $pair[0..31]) + (Get-Mpint $pair[32..63]))
        $signed = [byte[]]((Add-Length ([Text.Encoding]::ASCII.GetBytes('ecdsa-sha2-nistp256'))) + (Add-Length $signature))
        return ,[byte[]](@([byte]14) + (Add-Length $signed))
    }
    $key = [Security.Cryptography.CngKey]::Open($keyName, (New-Object Security.Cryptography.CngProvider($providerName)))
    $signer = New-Object Security.Cryptography.ECDsaCng($key)
    $signer.HashAlgorithm = [Security.Cryptography.CngAlgorithm]::Sha256
    $access = New-Object IO.Pipes.PipeSecurity
    $access.AddAccessRule((New-Object IO.Pipes.PipeAccessRule((New-Object Security.Principal.SecurityIdentifier('S-1-5-2')), 'FullControl', 'Deny')))
    $access.AddAccessRule((New-Object IO.Pipes.PipeAccessRule([Security.Principal.WindowsIdentity]::GetCurrent().User, 'FullControl', 'Allow')))
    while ($true) {
        $pipe = New-Object IO.Pipes.NamedPipeServerStream($pipeName, 'InOut', 1, 'Byte', 'Asynchronous', 65536, 65536, $access)
        try {
            [void]$ready.Set()
            $connecting = $pipe.WaitForConnectionAsync()
            while (-not $connecting.Wait(100)) {}
            while ($true) {
                $head = Read-Bytes $pipe 4
                if ($null -eq $head) { break }
                $size = Get-Number $head 0
                if ($size -lt 1 -or $size -gt 262144) { break }
                $message = Read-Bytes $pipe $size
                if ($null -eq $message) { break }
                $answer = Add-Length (Get-Answer $message $signer $blob)
                $pipe.Write($answer, 0, $answer.Length)
                $pipe.Flush()
            }
        } catch { Start-Sleep -Milliseconds 50 } finally { $pipe.Dispose() }
    }
}
$script:agentPipe = ''
$script:agentShell = $null
function Start-KeyAgent($chipKey) {
    # The pipe's name for ssh's IdentityAgent; one agent per process.
    if ($script:agentPipe) { return $script:agentPipe }
    $name = 'delfin-login-' + [guid]::NewGuid().ToString()
    $ready = New-Object Threading.ManualResetEventSlim($false)
    $shell = [Management.Automation.PowerShell]::Create()
    [void]$shell.AddScript($script:KeyAgent.ToString()).AddArgument($name).AddArgument($chipKey.Name).AddArgument($chipKey.Provider).AddArgument($chipKey.Blob).AddArgument($ready)
    [void]$shell.BeginInvoke()
    if (-not $ready.Wait(10000)) { $shell.Dispose(); return '' }
    $script:agentShell = $shell
    # With forward slashes: Windows' ssh does not find a pipe written with
    # backslashes in this option.
    $script:agentPipe = '//./pipe/' + $name
    return $script:agentPipe
}
function Get-LoginStateFile([string]$target) {
    $sha = [Security.Cryptography.SHA256]::Create()
    try { $id = -join ($sha.ComputeHash([Text.Encoding]::UTF8.GetBytes($target.ToLowerInvariant())) | ForEach-Object { $_.ToString('x2') }) } finally { $sha.Dispose() }
    return Join-Path $store ('login-' + $id.Substring(0,16) + '.state')
}
function Get-LoginState([string]$target, [string]$public) {
    # How far this server has moved from the key file to the chip's key:
    #   ''          not known to have it: both are offered
    #   registered  the server has the chip's key: only that one is offered
    #   proven      a login worked without the key file: the server is asked
    #               to drop the file's key
    #   moved       the server dropped it
    # Bound to the chip's key: with a new one it starts over.
    $file = Get-LoginStateFile $target
    if (-not (Test-Path -LiteralPath $file)) { return '' }
    $words = ([IO.File]::ReadAllText($file)).Trim() -split ' '
    if ($words.Count -ne 2 -or $words[1] -cne $public.Split(' ')[1] -or @('registered','proven','moved') -cnotcontains $words[0]) { return '' }
    return $words[0]
}
function Set-LoginState([string]$target, [string]$public, [string]$state) {
    $file = Get-LoginStateFile $target
    if ($state) { [IO.File]::WriteAllText($file, $state + ' ' + $public.Split(' ')[1]) }
    elseif (Test-Path -LiteralPath $file) { Remove-Item -LiteralPath $file -Force }
}
function Get-NextLoginState([string]$state, [bool]$known, [bool]$retired) {
    # After a dashboard connection that worked. $known, $retired: what the
    # server said (DELFIN_LOGIN_KEY). A login in state "registered" was made
    # without the key file, so the file is not needed there any more.
    if ($state -eq '') { if ($known) { return 'registered' } else { return '' } }
    if ($state -eq 'registered') { return 'proven' }
    if ($state -eq 'proven' -and $retired) { return 'moved' }
    return $state
}
function Get-LoginIdentity($p) {
    # What to log in with: ssh's options, the public key the server should
    # know, and the key file's public key it may drop.
    $login = [pscustomobject]@{ Options=@(); Public=''; Retire=''; State=''; InChip=$false; FromChip=$false }
    if (-not $p.RememberLogin) { return $login }
    $chipKey = $null
    try { $chipKey = Get-ChipKey } catch { $chipKey = $null }
    $pipe = ''
    if ($chipKey) { try { $pipe = Start-KeyAgent $chipKey } catch { $pipe = '' } }
    $file = $null
    # The key file is made only where there is no other way.
    try { $file = Get-LoginKey (-not $pipe) } catch { $file = $null }
    # IdentitiesOnly: offer these keys and no other. Without it, -i adds the
    # launcher's key to the agent's keys and every default ~/.ssh/id_* , and
    # each one offered is one of the server's MaxAuthTries. On a hardened
    # server (the lab Pi allows 3) the password prompt is then never reached,
    # or the connection is cut with "Too many authentication failures" --
    # which reads exactly like a refused password. Measured 2026-11-19: that
    # server offers publickey,password and allows three attempts.
    if (-not $pipe) {
        if ($file) { $login.Options = @('-o','IdentitiesOnly=yes','-i',$file.Key); $login.Public = $file.Public }
        return $login
    }
    $login.FromChip = $true
    $login.InChip = $chipKey.InChip
    $login.Public = $chipKey.Public
    $login.State = Get-LoginState ([string]$p.Target) $chipKey.Public
    $login.Options = @('-o','IdentitiesOnly=yes','-o',('IdentityAgent=' + $pipe),'-i',$chipKey.PublicFile)
    if ($file -and $login.State -eq '') { $login.Options += @('-i',$file.Key) }
    if ($file -and $login.State -eq 'proven') { $login.Retire = $file.Public }
    # No file any more: nothing is left to drop.
    if (-not $file -and $login.State -eq 'proven') { $login.State = 'moved' }
    return $login
}
function Remove-OldLoginKey {
    # The key file goes once every saved connection that remembers its login
    # works without it. $true when it was removed now.
    $key = Join-Path $env:USERPROFILE '.ssh\delfin_launcher_ed25519'
    if (-not (Test-Path -LiteralPath $key)) { return $false }
    $chipKey = Get-ChipKey
    if (-not $chipKey) { return $false }
    foreach ($p in @(Read-Profiles)) {
        if ($p.RememberLogin -and (Get-LoginState ([string]$p.Target) $chipKey.Public) -ne 'moved') { return $false }
    }
    # Someone uses it by hand as well.
    $config = Join-Path $env:USERPROFILE '.ssh\config'
    if ((Test-Path -LiteralPath $config) -and ([IO.File]::ReadAllText($config)).Contains('delfin_launcher_ed25519')) { return $false }
    Remove-Item -LiteralPath $key -Force
    if (Test-Path -LiteralPath ($key + '.pub')) { Remove-Item -LiteralPath ($key + '.pub') -Force }
    return $true
}
function Send-Invitation([string]$ssh, [string]$inviteKeyFile, [string]$target, [string]$public) {
    # One short connection with the invitation's key, whose only power on the
    # server is to add this PC's own key (delfin-people --enroll).
    $info = New-Object Diagnostics.ProcessStartInfo
    $info.FileName = $ssh
    $info.Arguments = ((@('-T') + @(Get-SSHOptions 'Copy') + @('-o','BatchMode=yes','-o','IdentitiesOnly=yes','-i',$inviteKeyFile,$target)) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
    $info.UseShellExecute = $false
    $info.RedirectStandardInput = $true
    $info.RedirectStandardOutput = $true
    $info.RedirectStandardError = $true
    $process = [Diagnostics.Process]::Start($info)
    try {
        $process.StandardInput.WriteLine($public)
        $process.StandardInput.Close()
        $said = $process.StandardOutput.ReadToEndAsync()
        $complained = $process.StandardError.ReadToEndAsync()
        if (-not $process.WaitForExit(60000)) { $process.Kill() }
        return [pscustomobject]@{ Done=($said.Result -match 'DELFIN_ENROLLED'); Detail=([string]$complained.Result).Trim() }
    } finally { $process.Dispose() }
}
function Get-ScriptVersion {
    # The server half (remote_bootstrap.sh, remote_launcher.py) is kept as
    # plain files in ~/.delfin-launcher/<version>/ on the server and run from
    # there. <version> is the first 16 hex digits of each file's SHA-256, so
    # a changed script gets a folder of its own; the full digests are checked
    # on the server before each start.
    # The folder sits directly in the home folder, not in ~/.cache: the home
    # folder is the one directory the account already has to trust (sshd's
    # StrictModes asks the same of it), while ~/.cache may be writable by
    # others, and whoever can rename entries in a folder on the path can swap
    # the scripts between the check and the start.
    $digests = @{}
    foreach ($name in @('remote_bootstrap.sh','remote_launcher.py')) {
        $digests[$name] = (Get-FileHash -Algorithm SHA256 -LiteralPath (Join-Path $PSScriptRoot $name)).Hash.ToLowerInvariant()
    }
    $folder = '.delfin-launcher/' + $digests['remote_bootstrap.sh'].Substring(0,16) + $digests['remote_launcher.py'].Substring(0,16)
    return [pscustomobject]@{ Folder=$folder; Bootstrap=$digests['remote_bootstrap.sh']; Launcher=$digests['remote_launcher.py'] }
}
function Assert-ScriptVersion($version) {
    # Folder and digests travel as bare words in the remote commands: the
    # fixed folder name and hex only.
    if ($version.Folder -notmatch '^\.delfin-launcher/[a-f0-9]{32}$' -or $version.Bootstrap -notmatch '^[a-f0-9]{64}$' -or $version.Launcher -notmatch '^[a-f0-9]{64}$') { throw 'Invalid launcher script version.' }
}
function Get-ScriptCheckCommand($version) {
    # Exit 0: both files are there, private to the account, with these
    # digests. Exit 10 (and DELFIN_SCRIPTS_MISSING): missing, changed, or not
    # a plain file of this account that only it can write; nothing runs and
    # the app copies them again. Exit 11: the home folder belongs to someone
    # else or others can write to it, or the folder or the one above it is
    # a link, belongs to someone else, or cannot be made owner-only; nothing
    # runs. Nothing is created here, and no failing step is ignored.
    # Afterwards every folder on the path to the scripts can be changed by
    # this account alone, so what was checked is what the login shell runs.
    # $1 is the folder below HOME, $2 and $3 the digests (hex only).
    $checkScript = 'umask 077 && cd || exit 11; [ -O . ] && case $(ls -ld .) in ?????w*|????????w*) false;; esac || { echo DELFIN: The home folder belongs to another account or others can write to it. The launcher does not run from it. >&2; exit 11; }; [ -d $1 ] || { echo DELFIN_SCRIPTS_MISSING; exit 10; }; [ ! -L ${1%/*} ] && [ ! -L $1 ] && cd $1 && [ -O . ] && [ -O .. ] && chmod 700 . .. || { echo DELFIN: The launcher folder ~/$1 is not private to this account. Remove ~/${1%/*}, then connect again. >&2; exit 11; }; for f in remote_bootstrap.sh remote_launcher.py; do [ -f $f ] && [ ! -L $f ] && [ -O $f ] || { echo DELFIN_SCRIPTS_MISSING; exit 10; }; case $(ls -ld $f) in ?????w*|????????w*) echo DELFIN_SCRIPTS_MISSING; exit 10;; esac; done; printf ''%s  %s\n'' $2 remote_bootstrap.sh $3 remote_launcher.py | sha256sum -c --status || { echo DELFIN_SCRIPTS_MISSING; exit 10; }'
    Assert-ScriptVersion $version
    return 'bash -c ' + (Shell-Quote $checkScript) + ' delfin ' + $version.Folder + ' ' + $version.Bootstrap + ' ' + $version.Launcher
}
function Get-ScriptInstallCommand($version, [int]$bootstrapSize) {
    # The copy's server side. The two scripts arrive on standard input,
    # remote_bootstrap.sh ($4 bytes) then remote_launcher.py, and are written
    # into a FRESH folder made here (mktemp, owner-only) inside
    # ~/.delfin-launcher, checked against both digests, and only then renamed
    # to <version>, replacing an older copy. The only existing folder whose
    # mode changes is ~/.delfin-launcher itself, and only once it is found to
    # belong to the account. The new folder and files are made owner-only
    # explicitly: a default ACL on the home folder overrides the umask (files
    # arrive 0664). mv -T renames onto the version's name and never into it:
    # when a copy from another PC lands first, that one stays (the start
    # checks it). Exit 11: the home folder or ~/.delfin-launcher is not the
    # account's own and private; exit 12: what arrived is not the scripts.
    $installScript = 'umask 077 && cd || exit 11; [ -O . ] && case $(ls -ld .) in ?????w*|????????w*) false;; esac || { echo DELFIN: The home folder belongs to another account or others can write to it. The launcher does not run from it. >&2; exit 11; }; mkdir -p ${1%/*} && [ ! -L ${1%/*} ] && cd ${1%/*} && [ -O . ] && chmod 700 . || { echo DELFIN: The launcher folder ~/${1%/*} is not private to this account. Remove it, then connect again. >&2; exit 11; }; n=$(mktemp -d ${1##*/}.new.XXXXXXXX) || exit 11; trap ''rm -rf -- $n'' EXIT; cat > $n/upload && head -c $4 $n/upload > $n/remote_bootstrap.sh && tail -c +$(($4 + 1)) $n/upload > $n/remote_launcher.py && rm -- $n/upload || exit 12; chmod 700 $n && chmod 600 $n/remote_bootstrap.sh $n/remote_launcher.py || exit 11; (cd $n && printf ''%s  %s\n'' $2 remote_bootstrap.sh $3 remote_launcher.py | sha256sum -c --status) || exit 12; rm -rf -- ${1##*/} || exit 11; mv -T -- $n ${1##*/} || { [ -d ${1##*/} ] && [ ! -L ${1##*/} ]; } || exit 11'
    Assert-ScriptVersion $version
    if ($bootstrapSize -lt 1 -or $bootstrapSize -gt 16MB) { throw 'Invalid launcher script size.' }
    return 'bash -c ' + (Shell-Quote $installScript) + ' delfin ' + $version.Folder + ' ' + $version.Bootstrap + ' ' + $version.Launcher + ' ' + $bootstrapSize
}
function Get-RemoteCommand($p, [string]$role, [string]$tunnelPath = '', [string]$publicKey = '', $version, [string]$retireKey = '') {
    # ONE SSH connection: the check of the server's copy, then -- only when
    # it is exact -- the login shell on the copied bootstrap. A separate
    # check connection cost one more password and OTP on every start; on a
    # cluster with one-time codes that was two codes for every connection.
    # A missing or changed copy ends the connection with exit 10 and
    # DELFIN_SCRIPTS_MISSING: the app copies the files (Copy-ServerScripts)
    # and connects again. '&&' reads the same in sh, bash, zsh and tcsh, so
    # the account's login shell does not matter. The check runs in a bash of its own: its
    # umask does not reach the dashboard.
    # The login shell sources the copied bootstrap; its positional parameters
    # are the arguments after 'delfin'. Only file paths and data travel.
    $check = Get-ScriptCheckCommand $version
    $bootstrap = '. ~/' + $version.Folder + '/remote_bootstrap.sh'
    $launcher = '~/' + $version.Folder + '/remote_launcher.py'
    return $check + ' && ' + 'bash -ilc ' + (Shell-Quote $bootstrap) + ' delfin ' + [int]$p.Port + ' ' + (Shell-Quote $p.Directory) + ' ' + (Shell-Quote $p.Executable) + ' ' + (Shell-Quote $launcher) + ' ' + (Shell-Quote $role) + ' ' + (Shell-Quote $tunnelPath) + ' ' + $(if ($p.KeepSession) { '1' } else { '0' }) + ' ' + $(if ($p.OpenWorkingTerminal) { '1' } else { '0' }) + ' ' + (Shell-Quote (Get-PersonName)) + ' ' + (Shell-Quote $publicKey) + ' ' + (Shell-Quote $retireKey)
}
function Get-FreeLocalPort([int]$preferred) {
    $candidates = if ($preferred -eq 0) { @(0) } else { @($preferred..([Math]::Min(65535,$preferred+100))) + @(0) }
    foreach ($candidate in $candidates) {
        $listener = [Net.Sockets.TcpListener]::new([Net.IPAddress]::Loopback,[int]$candidate)
        try { $listener.Start(); return ([Net.IPEndPoint]$listener.LocalEndpoint).Port }
        catch { continue }
        finally { $listener.Stop() }
    }
    throw 'No local port available.'
}
function Get-SSHOptions([string]$kind, [int]$local = 0, [int]$remote = 0, [string]$tunnelPath = '') {
    $hasTunnel = $kind -eq 'Terminal' -and $local -ge 1024 -and $local -le 65535 -and $remote -ge 1024 -and $remote -le 65535
    $privateTunnel = $kind -eq 'Dashboard' -and $local -ge 1024 -and $local -le 65535 -and $tunnelPath -match '^/tmp/delfin-win-tunnel-[a-f0-9-]{36}/dashboard.sock$'
    $forwardingPolicy = if ($hasTunnel -or $privateTunnel) { 'ClearAllForwardings=no' } else { 'ClearAllForwardings=yes' }
    $options = @('-o','StrictHostKeyChecking=ask','-o','ForwardAgent=no','-o','ForwardX11=no','-o',$forwardingPolicy,'-o','PermitLocalCommand=no','-o','ServerAliveInterval=30','-o','ServerAliveCountMax=3','-o','ControlMaster=no','-o','ControlPath=none')
    # ssh sessions get a terminal (-tt); scp ('Copy') takes none.
    if ($kind -eq 'Dashboard' -or $kind -eq 'Terminal') { $options = @('-tt') + $options }
    if ($hasTunnel) {
        $options += @('-o','GatewayPorts=no','-o','ExitOnForwardFailure=yes','-L',"127.0.0.1:${local}:127.0.0.1:${remote}")
    }
    if ($privateTunnel) {
        $options += @('-o','GatewayPorts=no','-o','ExitOnForwardFailure=yes','-L',"127.0.0.1:${local}:$tunnelPath")
    }
    return $options
}
function Get-BrowserUrl([string]$encoded, [int]$port) {
    $url = [Text.Encoding]::UTF8.GetString([Convert]::FromBase64String($encoded))
    $uri = [Uri]$url
    if (-not $uri.IsAbsoluteUri -or $uri.Scheme -ne 'http' -or $uri.Host -ne '127.0.0.1' -or ($port -ne 0 -and $uri.Port -ne $port) -or $uri.Port -lt 1024 -or $uri.Port -gt 65535 -or $uri.UserInfo -or $uri.Fragment -or ($uri.AbsolutePath -ne '/' -and -not $uri.AbsolutePath.StartsWith('/voila/render/')) -or $uri.Query -notmatch '^\?token=[A-Za-z0-9_-]{32,128}(&session=[A-Za-z0-9%_.~+-]+)?$') {
        throw 'Invalid browser URL from the server.'
    }
    return $url
}
function Start-Window([string]$kind, [string]$id, [string]$title, [string]$connection = '') {
    # The dashboard connection runs in a console window of its own: a plain
    # Windows PowerShell started on this script, where OpenSSH asks for the
    # password and OTP.
    if ($PSCommandPath.Contains('"')) { throw 'Invalid installation path.' }
    if (@('Dashboard','Claude','Update','StopDashboard','StopAgents') -notcontains $kind) { throw 'Only the dashboard connection and the app''s server actions are started from the app.' }
    if (-not $connection) { $connection = [guid]::NewGuid().ToString() }
    $powershell = Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe'
    $arguments = if ($kind -eq 'Dashboard') {
        (@('-NoProfile','-ExecutionPolicy','RemoteSigned','-File',$PSCommandPath,'-Mode','Dashboard','-ProfileId',$id,'-ConnectionId',$connection) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
    } else {
        (@('-NoProfile','-ExecutionPolicy','RemoteSigned','-File',$PSCommandPath,'-Mode',$kind,'-ProfileId',$id,'-ConnectionId',$connection) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
    }
    $worker = Start-Process -FilePath $powershell -ArgumentList $arguments -WorkingDirectory $PSScriptRoot -PassThru
    # Connect Claude Code is a one-off window, not a connection to watch.
    if ($kind -eq 'Dashboard') { [void]$script:ownedConnections.Add([pscustomobject]@{ Profile=$id; Connection=$connection; Worker=$worker; Title=$title }) }
}
function Invoke-OpenSSH([string]$program, [string[]]$arguments, [byte[]]$standardInput = $null) {
    # One OpenSSH client run in this console (password and host-key prompts
    # included); a Disconnect from the app ends it. Returns the exit code.
    # $standardInput, when given, is written to the client's standard input,
    # which is then closed; OpenSSH reads passwords from the console, not
    # from there.
    $info = New-Object Diagnostics.ProcessStartInfo
    $info.FileName = $program
    $info.Arguments = ($arguments | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
    $info.WorkingDirectory = $PSScriptRoot
    $info.UseShellExecute = $false
    $info.RedirectStandardInput = $null -ne $standardInput
    $script:sshProcess = [Diagnostics.Process]::Start($info)
    try {
        $writing = $null
        # Written in the background: the pipe takes only a few kB until the
        # server reads, which is after the login.
        if ($null -ne $standardInput) { $writing = $script:sshProcess.StandardInput.BaseStream.WriteAsync($standardInput, 0, $standardInput.Length) }
        while (-not $script:sshProcess.WaitForExit(100)) {
            Update-WorkerControls
            if ($writing -and $writing.IsCompleted) { try { $script:sshProcess.StandardInput.Close() } catch {}; $writing = $null }
        }
        if ($script:disconnectRequested) { throw 'Disconnected.' }
        return $script:sshProcess.ExitCode
    } finally {
        if ($null -ne $standardInput) { try { $script:sshProcess.StandardInput.Close() } catch {} }
        $script:sshProcess.Dispose(); $script:sshProcess = $null
    }
}
# The defaults for the one-off windows (Connect Claude Code, Update): nothing
# to watch. The dashboard window defines its own (a Disconnect from the app).
function Update-WorkerControls {}
$script:disconnectRequested = $false
function Copy-ServerScripts([string]$target, [string[]]$identity, $version) {
    # The two scripts go over once per launcher version: before the first
    # start from this PC with this version (Get-ScriptsKnownFile), or when a
    # start reports a missing or different copy (exit 10). One ssh login,
    # the scripts' bytes on its standard input; the server side
    # (Get-ScriptInstallCommand) writes them into a fresh owner-only folder
    # and checks them before they take the version's place. No scp -r: in
    # SFTP mode (OpenSSH 9.6 measured) it gives every folder it copies into,
    # an existing ~/.cache included, the source folder's mode -- 0777 for a
    # source that reports 0777 -- whatever the server's umask.
    $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
    if (-not (Test-Path -LiteralPath $ssh)) { throw 'Windows OpenSSH ssh.exe is missing. See README.' }
    $bootstrap = [IO.File]::ReadAllBytes((Join-Path $PSScriptRoot 'remote_bootstrap.sh'))
    $launcher = [IO.File]::ReadAllBytes((Join-Path $PSScriptRoot 'remote_launcher.py'))
    $install = Get-ScriptInstallCommand $version $bootstrap.Length
    $payload = New-Object byte[] ($bootstrap.Length + $launcher.Length)
    [Array]::Copy($bootstrap, 0, $payload, 0, $bootstrap.Length)
    [Array]::Copy($launcher, 0, $payload, $bootstrap.Length, $launcher.Length)
    Write-Host 'Copying the DELFIN launcher scripts to the server (once per launcher version).' -ForegroundColor Cyan
    Write-Host 'This is a login of its own: a one-time code works only ONCE, so the start after it needs the NEXT code.' -ForegroundColor Cyan
    $started = [DateTime]::UtcNow
    $code = Invoke-OpenSSH $ssh (@('-T') + @(Get-SSHOptions 'Copy') + $identity + @($target, $install)) $payload
    if ($code -ne 0) { throw "Could not copy the launcher scripts to the server (exit code $code)." }
    # A copy that took a person typing was a login with questions. The next
    # login follows within seconds, while an authenticator app still shows
    # the code just used (TOTP: 30 s steps on the clock); the server refuses
    # it and asks again (bwUniCluster, 2026-12-07). So wait for the next
    # step. A key login (no typing) is fast and does not wait.
    if (([DateTime]::UtcNow - $started).TotalSeconds -ge 4) { Wait-NextOneTimeCode }
}
function Wait-NextOneTimeCode {
    # Until the next 30-second step of the clock (+1 s), when a one-time
    # code app shows a new code. At most 31 s, once per launcher version.
    $epoch = [DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds() / 1000.0
    $left = [int][Math]::Ceiling(30 - ($epoch % 30)) + 1
    Write-Host ''
    Write-Host ('If you used a one-time code: the next login comes in ' + $left + ' s, with a NEW code.') -ForegroundColor Cyan
    $until = [DateTime]::UtcNow.AddSeconds($left)
    while ([DateTime]::UtcNow -lt $until) { Update-WorkerControls; if ($script:disconnectRequested) { throw 'Disconnected.' }; Start-Sleep -Milliseconds 100 }
    Write-Host 'Now use the NEW code your app shows.' -ForegroundColor Cyan
}
function Get-ScriptsKnownFile([string]$target, $version) {
    # This PC's note that this server has had this launcher version's
    # scripts: named by the address and the version, holding nothing else.
    $sha = [Security.Cryptography.SHA256]::Create()
    try { $id = -join ($sha.ComputeHash([Text.Encoding]::UTF8.GetBytes($target.ToLowerInvariant())) | ForEach-Object { $_.ToString('x2') }) } finally { $sha.Dispose() }
    return Join-Path $store ('scripts-' + $id.Substring(0,16) + '-' + $version.Folder.Substring($version.Folder.Length - 32) + '.ok')
}

function Get-GitBlobId([string]$path) {
    # The id git gives this file's content: SHA-1 over "blob <length>", a
    # zero byte and the bytes. GitHub's folder listing names files by it.
    $content = [IO.File]::ReadAllBytes($path)
    $header = [Text.Encoding]::ASCII.GetBytes('blob ' + $content.Length + [char]0)
    $all = New-Object byte[] ($header.Length + $content.Length)
    [Array]::Copy($header, 0, $all, 0, $header.Length)
    [Array]::Copy($content, 0, $all, $header.Length, $content.Length)
    $sha = [Security.Cryptography.SHA1]::Create()
    try { return -join ($sha.ComputeHash($all) | ForEach-Object { $_.ToString('x2') }) } finally { $sha.Dispose() }
}
function Get-PublishedPackageId {
    # Which app package DELFIN's main branch publishes now: its id from
    # GitHub's listing of the tools folder, over HTTPS. Text is read, no
    # program is downloaded, and nothing about this PC or its servers is sent.
    $listing = 'https://api.github.com/repos/ComPlat/DELFIN/contents/tools?ref=main'
    try {
        [Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
        $entries = Invoke-RestMethod -Uri $listing -TimeoutSec 20 -MaximumRedirection 0
    } catch {
        throw ('Not installed: GitHub could not be asked which DELFIN app is the published one (' + $_.Exception.Message + '). Try again with internet access.')
    }
    $ids = @($entries | Where-Object { $_.name -ceq 'delfin-windows-launcher.zip' } | ForEach-Object { [string]$_.sha })
    if ($ids.Count -ne 1 -or $ids[0] -cnotmatch '^[0-9a-f]{40}$') { throw 'Not installed: GitHub''s answer does not name the published DELFIN app.' }
    return $ids[0]
}
function Assert-PublishedPackage([string]$zipPath, [string]$publishedId) {
    # The package comes from the server, and so do the checksums inside it:
    # they show a damaged copy, not a changed one. Whoever can write to the
    # server's copy -- an agent working in that checkout included -- would
    # otherwise choose what runs on this PC. Only the package published NOW
    # is taken; an older one that was published once would bring back
    # mistakes fixed since.
    if ($publishedId -cnotmatch '^[0-9a-f]{40}$' -or (Get-GitBlobId $zipPath) -cne $publishedId) {
        throw ('Not installed: the package on this server is not the DELFIN app published now. ' +
            'Usually the server''s DELFIN is older or newer than the published one; the file may also have been changed there. ' +
            'The published app: https://github.com/ComPlat/DELFIN/blob/main/tools/delfin-windows-launcher.zip (Download, extract, Update.cmd).')
    }
}
function New-PrivateFolder([string]$path) {
    # A new folder only this Windows user can open, from its first moment.
    # The temporary folder can grant another account write access, which a
    # plain new folder inherits: what was checked could then be swapped
    # before it runs. (SYSTEM and administrators can take any file anyway.)
    if (Test-Path -LiteralPath $path) { throw 'The temporary folder exists already.' }
    $me = [Security.Principal.WindowsIdentity]::GetCurrent().User
    $acl = New-Object Security.AccessControl.DirectorySecurity
    $acl.SetOwner($me)
    $acl.SetAccessRuleProtection($true, $false)
    $acl.AddAccessRule((New-Object Security.AccessControl.FileSystemAccessRule($me, 'FullControl', 'ContainerInherit,ObjectInherit', 'None', 'Allow')))
    [void][IO.Directory]::CreateDirectory($path, $acl)
    $now = [IO.Directory]::GetAccessControl($path)
    $others = @($now.GetAccessRules($true, $true, [Security.Principal.SecurityIdentifier]) | Where-Object { $_.IdentityReference -ne $me })
    if ($others.Count -gt 0 -or $now.GetOwner([Security.Principal.SecurityIdentifier]) -ne $me) { throw 'A private temporary folder could not be made.' }
}

if ($Mode -eq 'Validate') { return }

function Get-ClaudeServerName([string]$target) {
    # The name Claude Code lists this DELFIN agent under: delfin-<host>.
    $hostPart = ([string]$target -split '@')[-1]
    $name = [regex]::Replace($hostPart.ToLowerInvariant(), '[^a-z0-9]+', '-').Trim('-')
    if (-not $name) { $name = 'server' }
    return 'delfin-' + $name
}
function Get-ClaudeKey {
    # Claude Code's own key for DELFIN: made here, on this PC, never sent
    # anywhere but its public half. On the server it may start nothing but
    # DELFIN's agent door (delfin.agent.remote_gate) -- no shell.
    $folder = Join-Path $env:USERPROFILE '.ssh'
    $key = Join-Path $folder 'delfin_claude_ed25519'
    if (-not (Test-Path -LiteralPath $key)) {
        $keygen = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh-keygen.exe'
        if (-not (Test-Path -LiteralPath $keygen)) { throw 'Windows OpenSSH (ssh-keygen.exe) is missing. See README.' }
        [void][IO.Directory]::CreateDirectory($folder)
        $info = New-Object Diagnostics.ProcessStartInfo
        $info.FileName = $keygen
        $info.Arguments = (@('-q','-t','ed25519','-N','','-C',('delfin-claude-' + (Get-PersonName)),'-f',$key) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
        $info.UseShellExecute = $false
        $made = [Diagnostics.Process]::Start($info)
        $made.WaitForExit()
        if ($made.ExitCode -ne 0) { throw 'The Claude Code key could not be made.' }
    }
    $line = (Get-Content -LiteralPath ($key + '.pub') -Raw).Trim()
    if ($line -notmatch '^ssh-ed25519 [A-Za-z0-9+/]+={0,2}( [A-Za-z0-9@._-]{1,64})?$') { throw 'The Claude Code key is not a plain ed25519 key.' }
    return [pscustomobject]@{ Key=$key; Public=$line }
}
function Get-ClaudeServerArgs([string]$target, [string]$key) {
    # How Claude Code reaches the door: ssh without a terminal, no
    # forwarding, this key only, a known host only, no questions.
    $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
    return @($ssh,'-T','-o','BatchMode=yes','-o','StrictHostKeyChecking=yes','-o','IdentitiesOnly=yes','-i',$key,'-o','ClearAllForwardings=yes','-o','ForwardAgent=no','-o','ForwardX11=no','-o','ServerAliveInterval=30',$target)
}
#: The files a package may hold: exactly the program's own (Install.ps1's
#: list, SHA256SUMS.txt, START-HERE.txt). An invitation (invite.json,
#: invite_key) never comes with an update.
$script:PackageFiles = @('Install.cmd','Update.cmd','Uninstall.cmd','DELFIN.ps1','Install.ps1','Uninstall.ps1','remote_launcher.py','remote_bootstrap.sh','Test-Launcher.ps1','README.md','DELFIN_logo.png','DELFIN.ico','START-HERE.txt','SHA256SUMS.txt')
function Test-UpdatePackage([string]$zipPath, [string]$into) {
    # Unpack the package into $into and check it before anything of it runs:
    # only the known files, under windows-launcher/ only, each one matching
    # the package's own SHA256SUMS.txt, every listed file present.
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $zip = [IO.Compression.ZipFile]::OpenRead($zipPath)
    try {
        $folder = Join-Path $into 'windows-launcher'
        [void][IO.Directory]::CreateDirectory($folder)
        foreach ($entry in $zip.Entries) {
            if ($entry.FullName.EndsWith('/')) { continue }
            if ($entry.FullName -notmatch '^windows-launcher/([A-Za-z0-9_.-]+)$' -or $script:PackageFiles -notcontains $Matches[1]) {
                throw ('The update package holds an unexpected file: ' + $entry.FullName)
            }
            [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, (Join-Path $folder $Matches[1]), $true)
        }
    } finally { $zip.Dispose() }
    $sums = Join-Path $folder 'SHA256SUMS.txt'
    if (-not (Test-Path -LiteralPath $sums)) { throw 'The update package has no checksums.' }
    $listed = @{}
    foreach ($row in (Get-Content -LiteralPath $sums)) {
        if ($row -notmatch '^([0-9a-f]{64})  ([A-Za-z0-9_.-]+)$') { throw 'The update checksums are not readable.' }
        $listed[$Matches[2]] = $Matches[1]
    }
    foreach ($file in (Get-ChildItem -LiteralPath $folder -File)) {
        if ($file.Name -eq 'SHA256SUMS.txt') { continue }
        if (-not $listed.ContainsKey($file.Name)) { throw ('Not in the checksums: ' + $file.Name) }
        $hash = (Get-FileHash -LiteralPath $file.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
        if ($hash -ne $listed[$file.Name]) { throw ('Checksum mismatch: ' + $file.Name) }
    }
    foreach ($name in $listed.Keys) {
        if (-not (Test-Path -LiteralPath (Join-Path $folder $name))) { throw ('Missing from the package: ' + $name) }
    }
    foreach ($name in @('DELFIN.ps1','Install.ps1','remote_launcher.py','remote_bootstrap.sh')) {
        if (-not $listed.ContainsKey($name)) { throw ('The package lacks ' + $name) }
    }
    return $folder
}
if ($Mode -eq 'Update') {
    # "Update": the Windows package the connected server's DELFIN carries,
    # over the same SSH login. It is installed (by its own Install.ps1, saved
    # connections kept) only when it is the package DELFIN publishes on
    # GitHub: the server delivers it, GitHub says whether it is the real one.
    $Host.UI.RawUI.WindowTitle = 'DELFIN - Update'
    $work = $null
    try {
        $all = @(Read-Profiles)
        if ($ProfileId) { $all = @($all | Where-Object { $_.Id -eq $ProfileId }) }
        if ($all.Count -eq 0) { throw 'No saved connection: connect once, then update.' }
        $p = $all[0]
        if ($all.Count -gt 1) {
            Write-Host 'From which server should DELFIN take the update?'
            for ($i = 0; $i -lt $all.Count; $i++) { Write-Host ('  ' + ($i + 1) + ') ' + $all[$i].Name) }
            $pick = Read-Host 'Number'
            $n = 0
            if (-not [int]::TryParse($pick, [ref]$n) -or $n -lt 1 -or $n -gt $all.Count) { throw 'No server chosen.' }
            $p = $all[$n - 1]
        }
        Check-Profile $p
        $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
        if (-not (Test-Path $ssh)) { throw 'Windows OpenSSH Client is missing. See README.' }
        $login = Get-LoginIdentity $p
        $identity = @($login.Options)
        $publicLogin = $login.Public
        $version = Get-ScriptVersion
        Write-Host ('Asking ' + $p.Target + ' for the current DELFIN app...')
        Write-Host 'If asked: TYPE the password (paste with a right-click, not Ctrl+V).'
        $output = ''
        for ($attempt = 0; $attempt -lt 2; $attempt++) {
            $remote = Get-RemoteCommand $p 'launcher-package' '' $publicLogin $version
            $info = New-Object Diagnostics.ProcessStartInfo
            $info.FileName = $ssh
            $info.Arguments = ((@('-T') + @(Get-SSHOptions 'Copy') + $identity + @([string]$p.Target, $remote)) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
            $info.UseShellExecute = $false
            $info.RedirectStandardOutput = $true
            $info.StandardOutputEncoding = [Text.UTF8Encoding]::new($false)
            $run = [Diagnostics.Process]::Start($info)
            $output = $run.StandardOutput.ReadToEnd()
            $run.WaitForExit()
            if ($run.ExitCode -eq 10 -and $output -match 'DELFIN_SCRIPTS_MISSING' -and $attempt -eq 0) {
                Copy-ServerScripts ([string]$p.Target) $identity $version
                continue
            }
            break
        }
        if ($output -notmatch 'DELFIN_PACKAGE_PATH:(/[A-Za-z0-9._/-]+/delfin-windows-launcher\.zip)\r?(\n|$)') {
            throw 'The server named no DELFIN app package (an older server DELFIN, or none there).'
        }
        $remotePackage = $Matches[1]
        $work = Join-Path ([IO.Path]::GetTempPath()) ('delfin-update-' + [guid]::NewGuid().ToString())
        New-PrivateFolder $work
        $zipPath = Join-Path $work 'package.zip'
        # Copied as the app copies its server scripts: scp over the same login.
        function Update-WorkerControls {}
        $script:disconnectRequested = $false
        $scp = Join-Path $env:SystemRoot 'System32\OpenSSH\scp.exe'
        $code = Invoke-OpenSSH $scp (@('-q') + @(Get-SSHOptions 'Copy') + $identity + @(([string]$p.Target + ':' + $remotePackage), $zipPath))
        if ($code -ne 0 -or -not (Test-Path -LiteralPath $zipPath)) { throw "The package could not be copied from the server (exit code $code)." }
        if ((Get-Item -LiteralPath $zipPath).Length -gt 16MB) { throw 'The package is larger than any DELFIN app package.' }
        # Before anything is unpacked.
        Assert-PublishedPackage $zipPath (Get-PublishedPackageId)
        $folder = Test-UpdatePackage $zipPath (Join-Path $work 'unpacked')
        Write-Host 'Package checked: it is the DELFIN app published on GitHub.' -ForegroundColor Green
        $installed = Split-Path -Parent $PSCommandPath
        $changed = @($script:PackageFiles | Where-Object {
            $new = Join-Path $folder $_
            $old = Join-Path $installed $_
            (Test-Path -LiteralPath $new) -and $_ -ne 'SHA256SUMS.txt' -and $_ -ne 'START-HERE.txt' -and (
                -not (Test-Path -LiteralPath $old) -or
                (Get-FileHash -LiteralPath $new -Algorithm SHA256).Hash -ne (Get-FileHash -LiteralPath $old -Algorithm SHA256).Hash)
        })
        if ($changed.Count -eq 0) {
            Write-Host 'DELFIN is up to date: the server has the same version.' -ForegroundColor Green
        } else {
            Write-Host ('A newer DELFIN app is available (' + $changed.Count + ' file(s) differ: ' + ($changed -join ', ') + ').')
            Write-Host 'Installing closes DELFIN and its connections; a session kept on the server stays there.'
            $answer = Read-Host 'Install it now? (y/N)'
            if ($answer -eq 'y' -or $answer -eq 'Y') {
                # Its own window: Install.ps1 closes every DELFIN window, this one included.
                $powershell = Join-Path $env:SystemRoot 'System32\WindowsPowerShell\v1.0\powershell.exe'
                $installer = Join-Path $folder 'Install.ps1'
                $arguments = (@('-NoProfile','-ExecutionPolicy','RemoteSigned','-File',$installer,'-CloseRunning','-StartAfter') | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
                Start-Process -FilePath $powershell -ArgumentList $arguments -WorkingDirectory $folder
                $work = $null            # the installer still needs the files
                return
            }
            Write-Host 'Not installed.'
        }
    } catch {
        Write-Host $_.Exception.Message -ForegroundColor Red
    } finally {
        if ($work -and (Test-Path -LiteralPath $work)) { Remove-Item -LiteralPath $work -Recurse -Force -ErrorAction SilentlyContinue }
    }
    [void](Read-Host 'Press Enter to close')
    return
}
function Invoke-ServerRole($p, [string]$role, [string]$stdinText = '') {
    # One short SSH connection that runs a bootstrap role on the server (the
    # same login, the same copied scripts as the dashboard); its output, with
    # a first copy of the scripts when the server has none of this version.
    $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
    if (-not (Test-Path $ssh)) { throw 'Windows OpenSSH Client is missing. See README.' }
    $login = Get-LoginIdentity $p
    $identity = @($login.Options)
    $publicLogin = $login.Public
    $version = Get-ScriptVersion
    $output = ''
    for ($attempt = 0; $attempt -lt 2; $attempt++) {
        $remote = Get-RemoteCommand $p $role '' $publicLogin $version
        $info = New-Object Diagnostics.ProcessStartInfo
        $info.FileName = $ssh
        $info.Arguments = ((@('-T') + @(Get-SSHOptions 'Copy') + $identity + @([string]$p.Target, $remote)) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
        $info.UseShellExecute = $false
        $info.RedirectStandardInput = $true
        $info.RedirectStandardOutput = $true
        $info.StandardOutputEncoding = [Text.UTF8Encoding]::new($false)
        $run = [Diagnostics.Process]::Start($info)
        if ($stdinText) { $run.StandardInput.WriteLine($stdinText) }
        $run.StandardInput.Close()
        $output = $run.StandardOutput.ReadToEnd()
        $run.WaitForExit()
        if ($run.ExitCode -eq 10 -and $output -match 'DELFIN_SCRIPTS_MISSING' -and $attempt -eq 0) {
            Copy-ServerScripts ([string]$p.Target) $identity $version
            continue
        }
        break
    }
    return $output
}
if ($Mode -eq 'StopDashboard' -or $Mode -eq 'StopAgents') {
    # "More > Stop the dashboard / Stop all agents": the server's own commands
    # (delfin-voila stop, delfin-agent stop-all --yes), as the logged-in person.
    $Host.UI.RawUI.WindowTitle = $(if ($Mode -eq 'StopDashboard') { 'DELFIN - Stop dashboard' } else { 'DELFIN - Stop all agents' })
    try {
        $matchingProfiles = @(Read-Profiles | Where-Object { $_.Id -eq $ProfileId })
        if ($matchingProfiles.Count -ne 1) { throw 'Connection not found.' }
        $p = $matchingProfiles[0]
        Check-Profile $p
        $role = if ($Mode -eq 'StopDashboard') { 'stop-dashboard' } else { 'stop-agents' }
        Write-Host ('Connecting to ' + $p.Target + ' ...')
        Write-Host 'If asked: TYPE the password (paste with a right-click, not Ctrl+V).'
        $output = Invoke-ServerRole $p $role
        $output -split "`n" | Where-Object { $_.Trim() -and $_ -notmatch '^DELFIN_' } | ForEach-Object { Write-Host $_.TrimEnd() }
        if ($output -match 'DELFIN_ACTION_DONE') { Write-Host 'Done.' -ForegroundColor Green } else { Write-Host 'The server did not confirm it; read the lines above.' -ForegroundColor Yellow }
    } catch {
        Write-Host $_.Exception.Message -ForegroundColor Red
    }
    [void](Read-Host 'Press Enter to close')
    return
}
if ($Mode -eq 'Claude') {
    # "Connect Claude Code": make this PC's Claude key, register it through
    # the normal login (the server takes it only when the person switched
    # Claude Code access on in DELFIN's Settings), then tell Claude Code.
    $Host.UI.RawUI.WindowTitle = 'DELFIN - Connect Claude Code'
    try {
        $matchingProfiles = @(Read-Profiles | Where-Object { $_.Id -eq $ProfileId })
        if ($matchingProfiles.Count -ne 1) { throw 'Connection not found.' }
        $p = $matchingProfiles[0]
        Check-Profile $p
        $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
        if (-not (Test-Path $ssh)) { throw 'Windows OpenSSH Client is missing. See README.' }
        $claudeKey = Get-ClaudeKey
        $login = Get-LoginIdentity $p
        $identity = @($login.Options)
        $publicLogin = $login.Public
        $version = Get-ScriptVersion
        Write-Host ('Registering Claude Code with DELFIN on ' + $p.Target)
        Write-Host 'If asked: TYPE the password (paste with a right-click, not Ctrl+V).'
        $output = ''
        for ($attempt = 0; $attempt -lt 2; $attempt++) {
            $remote = Get-RemoteCommand $p 'claude-enroll' '' $publicLogin $version
            $info = New-Object Diagnostics.ProcessStartInfo
            $info.FileName = $ssh
            $info.Arguments = ((@('-T') + @(Get-SSHOptions 'Copy') + $identity + @([string]$p.Target, $remote)) | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
            $info.UseShellExecute = $false
            $info.RedirectStandardInput = $true
            $info.RedirectStandardOutput = $true
            $info.StandardOutputEncoding = [Text.UTF8Encoding]::new($false)
            $run = [Diagnostics.Process]::Start($info)
            $run.StandardInput.WriteLine($claudeKey.Public)
            $run.StandardInput.Close()
            $output = $run.StandardOutput.ReadToEnd()
            $run.WaitForExit()
            if ($run.ExitCode -eq 10 -and $output -match 'DELFIN_SCRIPTS_MISSING' -and $attempt -eq 0) {
                Copy-ServerScripts ([string]$p.Target) $identity $version
                continue
            }
            break
        }
        if ($output -notmatch 'DELFIN_CLAUDE_ENROLLED:([a-z0-9_.-]+)') {
            $output -split "`n" | Where-Object { $_ -match 'DELFIN:' } | ForEach-Object { Write-Host $_.Trim() -ForegroundColor Yellow }
            throw 'Claude Code was not registered. Switch it on first: DELFIN dashboard > Settings > Claude Code access.'
        }
        Write-Host ('Registered on the server for: ' + $Matches[1]) -ForegroundColor Green
        $name = Get-ClaudeServerName ([string]$p.Target)
        $serverArgs = Get-ClaudeServerArgs ([string]$p.Target) $claudeKey.Key
        # Claude Code's command: on PATH (an npm or native install), else the
        # one the Claude desktop app keeps for its Code tab: %APPDATA%\Claude
        # for the installer version, %LOCALAPPDATA%\Claude-Data\claude_<id>
        # for the Store (MSIX) one, under a version and hash folder that
        # changes with every update. The newest file wins.
        $claudeExe = ''
        $onPath = Get-Command claude -ErrorAction SilentlyContinue
        if ($onPath) { $claudeExe = $onPath.Source }
        if (-not $claudeExe) {
            $places = @(Join-Path $env:APPDATA 'Claude\claude-code')
            $places += @(Get-ChildItem -LiteralPath (Join-Path $env:LOCALAPPDATA 'Claude-Data') -Directory -Filter 'claude_*' -ErrorAction SilentlyContinue |
                ForEach-Object { Join-Path $_.FullName 'claude-code' })
            $bundled = $places | Where-Object { Test-Path -LiteralPath $_ } |
                ForEach-Object { Get-ChildItem -LiteralPath $_ -Filter 'claude.exe' -Recurse -File -ErrorAction SilentlyContinue } |
                Sort-Object LastWriteTime -Descending | Select-Object -First 1
            if ($bundled) { $claudeExe = $bundled.FullName }
        }
        if ($claudeExe) {
            & $claudeExe mcp remove $name -s user *> $null
            & $claudeExe mcp add $name -s user '--' @serverArgs   # quoted: Windows PowerShell drops a bare --
            if ($LASTEXITCODE -ne 0) { throw 'Claude Code did not take the entry (claude mcp add).' }
            Write-Host ("Claude Code knows it now as '" + $name + "'. Start a new Claude Code session to use it.") -ForegroundColor Green
        } else {
            $command = 'claude mcp add ' + $name + ' -s user -- ' + (($serverArgs | ForEach-Object { Quote-NativeArgument $_ }) -join ' ')
            Set-Clipboard -Value $command
            Write-Host 'Claude Code (the claude command) was not found on this PC.' -ForegroundColor Yellow
            Write-Host 'The line that adds DELFIN to it is on the clipboard; Claude Code itself can run it for you.'
            Write-Host 'Its tools appear in a NEW Claude Code session; one that is open now does not see them.'
        }
    } catch {
        Write-Host $_.Exception.Message -ForegroundColor Red
    }
    [void](Read-Host 'Press Enter to close')
    return
}

if ($Mode -ne 'App') {
    # tmux draws with ANSI control sequences; Windows PowerShell 5.1 and
    # Windows Terminal render them in their console.
    $env:TERM = 'xterm-256color'
    function Update-WorkerControls {
        if ($stopFile -and (Test-Path -LiteralPath $stopFile)) {
            $script:disconnectRequested = $true
            if ($null -ne $script:sshProcess -and -not $script:sshProcess.HasExited) { $script:sshProcess.Kill() }
        }
    }
    $sshProcess = $null
    $browserJob = $null
    $readyFile = $null
    $stopFile = $null
    $browserReadyFile = $null
    $disconnectRequested = $false
    $remoteClosed = $false
    try {
        $matchingProfiles = @(Read-Profiles | Where-Object { $_.Id -eq $ProfileId })
        if ($matchingProfiles.Count -ne 1) { throw 'Connection not found.' }
        $p = $matchingProfiles[0]
        Check-Profile $p
        $ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
        if (-not (Test-Path $ssh)) { throw 'Windows OpenSSH Client is missing. See README.' }
        $Host.UI.RawUI.WindowTitle = "SSH $Mode - $($p.Name)"
        # The password and OTP questions appear in THIS window. Opened from
        # the app it can land behind other windows (2026-12-07: the app said
        # "enter the OTP in the SSH window" and the window was only a
        # taskbar button), so it asks to come to the front. Windows may
        # refuse focus to a window that did not get the last click; then
        # its taskbar button flashes instead.
        try { [void](New-Object -ComObject WScript.Shell).AppActivate($Host.UI.RawUI.WindowTitle) } catch {}
        if ($ConnectionId -and ($ConnectionId -notmatch '^[a-f0-9-]{36}$' -or ($Mode -eq 'Terminal' -and ($LocalPort -lt 1024 -or $RemotePort -lt 1024)))) { throw 'Invalid tunnel request.' }
        $connection = if ($ConnectionId) { $ConnectionId } else { [guid]::NewGuid().ToString() }
        $readyFile = Join-Path $store ('connection-' + $connection + '.json')
        $stopFile = Join-Path $store ('connection-' + $connection + '.stop')
        $tunnelPath = ''
        if ($Mode -eq 'Dashboard') {
            $LocalPort = Get-FreeLocalPort ([int]$p.Port)
            $tunnelPath = '/tmp/delfin-win-tunnel-' + [guid]::NewGuid().ToString() + '/dashboard.sock'
        }
        $options = @(Get-SSHOptions $Mode $LocalPort $RemotePort $tunnelPath)
        $login = Get-LoginIdentity $p
        $identity = @($login.Options)
        $options += $identity
        $publicKey = $login.Public
        # An invitation (Install.ps1 kept its key as invite-<id>.key): one
        # short connection with that key, whose only power on the server is
        # to add this PC's own key (delfin-people --enroll). Afterwards the
        # invitation key is deleted and every login uses the PC's own key --
        # no password, and no fingerprint question (the server's keys came
        # with the invitation).
        $inviteKeyFile = Join-Path $store ('invite-' + $p.Id + '.key')
        if ($publicKey -and (Test-Path -LiteralPath $inviteKeyFile)) {
            Write-Host 'Registering this PC with the server (once, no password needed)...'
            $enrolled = Send-Invitation $ssh $inviteKeyFile ([string]$p.Target) $publicKey
            if (-not $enrolled.Done -and $login.FromChip -and $enrolled.Detail -match 'not one ed25519 public key') {
                # An older server takes only the key file's kind here and
                # keeps the invitation. The file gets this PC in; the chip's
                # key takes over from the first connection.
                $file = Get-LoginKey
                if ($file) {
                    $enrolled = Send-Invitation $ssh $inviteKeyFile ([string]$p.Target) $file.Public
                    $login = Get-LoginIdentity $p
                    $identity = @($login.Options)
                    $options = @(Get-SSHOptions $Mode $LocalPort $RemotePort $tunnelPath) + $identity
                }
            }
            if ($enrolled.Done) {
                Remove-Item -LiteralPath $inviteKeyFile -Force
                Write-Host 'This PC is registered. From now on it logs in by itself.' -ForegroundColor Green
            } else {
                if ($enrolled.Detail) { Write-Host $enrolled.Detail }
                Write-Host 'The invitation could not be used (expired, used already, or the server is not reachable).' -ForegroundColor Yellow
                Write-Host 'Ask whoever runs the server for a new one. Trying the normal login instead.'
            }
        }
        if ($Mode -eq 'Terminal') {
            Write-Host 'Working terminal. Password and OTP prompts are handled exclusively by OpenSSH.'
            Write-Host 'To paste a password here: right-click in this window. Ctrl+V does not paste into this console; it sends a control character, and the server sees a wrong password.'
            $version = Get-ScriptVersion
            $terminalCommand = Get-RemoteCommand $p 'terminal' '' $publicKey $version
            $terminalInfo = New-Object Diagnostics.ProcessStartInfo
            $terminalInfo.FileName = $ssh
            $terminalArgs = @($options) + @([string]$p.Target,$terminalCommand)
            $terminalInfo.Arguments = ($terminalArgs | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
            $terminalInfo.UseShellExecute = $false
            $sshProcess = [Diagnostics.Process]::Start($terminalInfo)
            [string]$sshProcess.Id | Set-Content -LiteralPath $readyFile -Encoding ASCII
            $sshProcess.WaitForExit()
            if ($sshProcess.ExitCode -eq 10 -and -not $disconnectRequested) {
                $sshProcess.Dispose()
                $sshProcess = $null
                Copy-ServerScripts ([string]$p.Target) $identity $version
                $sshProcess = [Diagnostics.Process]::Start($terminalInfo)
                [string]$sshProcess.Id | Set-Content -LiteralPath $readyFile -Encoding ASCII
                $sshProcess.WaitForExit()
            }
            Write-Host "SSH ended (exit code $($sshProcess.ExitCode))."
        } else {
            # The things that make a first login fail for someone who did
            # nothing wrong: pasting with Ctrl+V, which this console turns
            # into a control character so that a CORRECT password is
            # refused; being asked twice -- one prompt per SSH connection
            # (on a new launcher version the copy, then the dashboard) --
            # which reads as the password having been rejected; and typing
            # the same one-time code twice, which the server refuses because
            # a code works once (bwUniCluster, 2026-12-07). Said HERE,
            # before the first prompt and short enough to be read.
            Write-Host ''
            Write-Host '  The first time, you may be asked for the password up to three times. That is normal:' -ForegroundColor Cyan
            Write-Host '  one question per connection, not a refusal.' -ForegroundColor Cyan
            Write-Host '  A one-time code (OTP) works only ONCE: for each new question, wait for the NEXT code.' -ForegroundColor Cyan
            Write-Host '  TYPE the password. Ctrl+V does not work here - paste with a RIGHT-CLICK.' -ForegroundColor Cyan
            if ($publicKey) { Write-Host '  After this once, this PC is known and no password is asked again - except on servers that always ask (e.g. a cluster with one-time codes).' -ForegroundColor Cyan }
            Write-Host ''
            Write-Host 'Password and OTP are handled by OpenSSH itself; this app never sees them.'
            Write-Host 'On first login, compare the host fingerprint with the official server fingerprint.'
            $version = Get-ScriptVersion
            $remote = Get-RemoteCommand $p 'dashboard' $tunnelPath $publicKey $version $login.Retire
            $keyKnown = $false
            $keyRetired = $false
            # Copy before the first start of a launcher version from this
            # PC: two logins (copy, start) instead of three (a start that
            # finds no copy, the copy, the start again). On a cluster every
            # login is another one-time code, and a code works once
            # (bwUniCluster, 2026-12-07). Afterwards a start is one login.
            $knownFile = Get-ScriptsKnownFile ([string]$p.Target) $version
            $scriptsCopied = $false
            if (-not (Test-Path -LiteralPath $knownFile)) {
                Copy-ServerScripts ([string]$p.Target) $identity $version
                $scriptsCopied = $true
            }
            Write-Host 'The browser signs in automatically.'
            if ($p.KeepSession) {
                Write-Host 'Keep dashboard ON: close this SSH window or detach with Ctrl+B, then D. Reconnect: start the app again.'
            } else {
                Write-Host 'Keep dashboard OFF: closing this SSH window stops a dashboard newly started by this connection,'
                Write-Host 'unless Keep dashboard was switched on in the dashboard itself or another connection still uses it.'
                Write-Host 'A dashboard that was already running keeps its existing lifetime settings.'
            }
            Write-Host 'The Keep dashboard switch in the dashboard (top right) decides from then on.'
            Write-Host 'Ctrl+C in the dashboard explicitly stops it, even with Keep dashboard ON.'
            # Password/OTP use the inherited console; stdout is pumped without logging.
            # At most two starts: the second follows a copy of the scripts.
            while ($true) {
            $info = New-Object Diagnostics.ProcessStartInfo
            $info.FileName = $ssh
            $allArgs = @($options) + @([string]$p.Target, $remote)
            $info.Arguments = ($allArgs | ForEach-Object { Quote-NativeArgument $_ }) -join ' '
            $info.UseShellExecute = $false
            $info.RedirectStandardOutput = $true
            $info.StandardOutputEncoding = [Text.UTF8Encoding]::new($false)
            $sshProcess = [Diagnostics.Process]::Start($info)
            [string]$sshProcess.Id | Set-Content -LiteralPath $readyFile -Encoding ASCII
            $browserReadyFile = Join-Path $store ('connection-' + $connection + '.browser-ready')
            $opened = $false
            $scriptsMissing = $false
            while ($true) {
                Update-WorkerControls
                $readTask = $sshProcess.StandardOutput.ReadLineAsync()
                while (-not $readTask.Wait(100)) {
                    Update-WorkerControls
                }
                $line = $readTask.Result
                if ($null -eq $line) { break }
                if ($line -eq 'DELFIN_SCRIPTS_MISSING') { $scriptsMissing = $true; continue }
                if ($line -eq 'DELFIN_LOGIN_KEY:known') { $keyKnown = $true; continue }
                if ($line -eq 'DELFIN_LOGIN_KEY:retired') { $keyRetired = $true; continue }
                if ($line -match '^DELFIN_BROWSER:([A-Za-z0-9+/=]+)$') {
                    $url = Get-BrowserUrl $Matches[1] 0
                    $remoteUri = [Uri]$url
                    $actualLocal = $LocalPort
                    $builder = New-Object UriBuilder($url)
                    $builder.Port = $actualLocal
                    $url = $builder.Uri.AbsoluteUri
                    $handoffFile = $readyFile
                    Write-Host "Dashboard server port: $($remoteUri.Port); local tunnel port: $actualLocal"
                    $browserJob = Start-Job -ArgumentList $url,$actualLocal,$handoffFile,$browserReadyFile -ScriptBlock {
                        param($url,$local,$readyFile,$browserReadyFile)
                        $deadline = [DateTime]::UtcNow.AddMinutes(5)
                        while ([DateTime]::UtcNow -lt $deadline) {
                            try {
                                if (Test-Path -LiteralPath $readyFile) {
                                    $owner = [int](Get-Content -LiteralPath $readyFile -Raw)
                                    $connection = Get-NetTCPConnection -LocalAddress '127.0.0.1' -LocalPort $local -State Listen -ErrorAction Stop
                                    if ($connection.OwningProcess -contains $owner) {
                                        $probe = Invoke-WebRequest -Uri "http://127.0.0.1:$local/login" -UseBasicParsing -TimeoutSec 2
                                        if ($probe.StatusCode -eq 200) { Start-Process $url; [IO.File]::WriteAllText($browserReadyFile,'ready'); return }
                                    }
                                    if (-not (Get-Process -Id $owner -ErrorAction SilentlyContinue)) { throw 'SSH tunnel ended.' }
                                }
                            } catch {}
                            Start-Sleep -Seconds 2
                        }
                        Write-Output 'Browser startup timed out after 5 minutes. Check the dashboard terminal and SSH login.'
                    }
                    $url = $null
                    $opened = $true
                    # The scripts were there: the next start skips the copy.
                    try { [IO.File]::WriteAllText($knownFile, '') } catch {}
                    if ($login.FromChip) {
                        try {
                            Set-LoginState ([string]$p.Target) $publicKey (Get-NextLoginState $login.State $keyKnown $keyRetired)
                            if (Remove-OldLoginKey) { Write-Host 'The old login key file of this PC is no longer needed and was deleted.' -ForegroundColor Green }
                        } catch {}
                    }
                    break
                }
                [Console]::WriteLine($line)
            }
            if ($scriptsMissing -and -not $opened -and -not $scriptsCopied -and -not $disconnectRequested) {
                $sshProcess.WaitForExit()
                if ($sshProcess.ExitCode -eq 10) {
                    $sshProcess.Dispose()
                    $sshProcess = $null
                    Copy-ServerScripts ([string]$p.Target) $identity $version
                    $scriptsCopied = $true
                    continue
                }
            }
            break
            }
            if ($opened) {
                # Read one decoded character so a short final marker cannot wait for a full buffer.
                $closedMarker = 'DELFIN_CONNECTION_CLOSED:' + ([IO.Path]::GetFileName([IO.Path]::GetDirectoryName($tunnelPath)))
                $tail = ''
                $oneChar = New-Object char[] 1
                while ($true) {
                    Update-WorkerControls
                    $readTask = $sshProcess.StandardOutput.ReadAsync($oneChar,0,1)
                    while (-not $readTask.Wait(100)) {
                        Update-WorkerControls
                    }
                    if ($readTask.Result -eq 0) { break }
                    $chunk = [string]$oneChar[0]
                    [Console]::Write($chunk)
                    $tail += $chunk
                    if ($tail.Contains($closedMarker)) {
                        $remoteClosed = $true
                        # Remote cleanup has finished. Close lingering SSH channels/PTY holders.
                        if (-not $sshProcess.HasExited) { $sshProcess.Kill() }
                        break
                    }
                    if ($tail.Length -gt 512) { $tail = $tail.Substring($tail.Length-512) }
                }
            }
            $sshProcess.WaitForExit()
            Write-Host "SSH ended (exit code $($sshProcess.ExitCode))."
            # The login was refused and the dashboard never opened. On a
            # server that takes no passwords this is where a new person
            # stops: the launcher registers a PC during its first PASSWORD
            # login, so where there is none the key is added once you are
            # in, and you get in with the key.
            #
            # The way out is for the server's owner to add this PC's public
            # key, which means getting one line off this machine. Telling
            # someone to open a console and print a file from a dotted
            # folder is where that fails, so the line is put on their
            # desktop as a file they can attach to a mail. The PUBLIC half
            # only; the private key never leaves this PC.
            if ($sshProcess.ExitCode -ne 0 -and -not $opened -and $login.FromChip) {
                # Offer the key file again next time, where there is one.
                try { Set-LoginState ([string]$p.Target) $publicKey '' } catch {}
            }
            $loginKey = $null
            if ($sshProcess.ExitCode -ne 0 -and -not $opened -and $publicKey) {
                # The key this PC logs in with. A PC with a key store never
                # gets a key file for this: a delfin-people that takes only
                # ed25519 needs the server's DELFIN updated first.
                if ($login.FromChip) { $loginKey = [pscustomobject]@{ Public=$publicKey } }
                else { try { $loginKey = Get-LoginKey $false } catch {} }
            }
            if ($loginKey) {
                try {
                    $note = Join-Path ([Environment]::GetFolderPath('Desktop')) 'DELFIN-key-for-the-server-owner.txt'
                    $text = @(
                        'The DELFIN launcher could not log in to ' + [string]$p.Target + '.',
                        '',
                        'If you were given no password, this PC is not known to the server yet.',
                        'Send THIS FILE to whoever runs the server. It holds the public half of',
                        'this PC''s key - it is not secret, and it is not your password.',
                        '',
                        'They add it with one command:',
                        '',
                        '    delfin-people --add-key ' + (Get-PersonName) + ' < this-file.txt',
                        '',
                        'Then start DELFIN again. No password will be needed.',
                        '',
                        $loginKey.Public) -join [Environment]::NewLine
                    [IO.File]::WriteAllText($note, $text)
                    Write-Host ''
                    Write-Host '  The login was refused.' -ForegroundColor Yellow
                    Write-Host '  If you were given no password, this PC is not known to the server.' -ForegroundColor Yellow
                    Write-Host '  A file is now on your desktop:' -ForegroundColor Yellow
                    Write-Host '    DELFIN-key-for-the-server-owner.txt' -ForegroundColor Yellow
                    Write-Host '  Send it to whoever runs the server, then start DELFIN again.' -ForegroundColor Yellow
                    Write-Host ''
                } catch {
                    Write-Host 'The login was refused, and this PC key could not be written to the desktop:'
                    Write-Host $loginKey.Public
                }
            }

        }

    } catch {
        Write-Host $_.Exception.Message -ForegroundColor Red
        if ($ConnectionId -and -not $disconnectRequested) { [void](Read-Host 'Press Enter to close') }
    }
    finally {
        if ($browserJob) { Stop-Job $browserJob; Receive-Job $browserJob; Remove-Job $browserJob }
        if ($readyFile -and (Test-Path -LiteralPath $readyFile)) { Remove-Item -LiteralPath $readyFile -Force }
        if ($null -ne $sshProcess) {
            if (-not $sshProcess.HasExited) { $sshProcess.Kill(); $sshProcess.WaitForExit() }
            if ($sshProcess.ExitCode -ne 0 -and -not $disconnectRequested -and -not $remoteClosed -and $ConnectionId) {
                [void](Read-Host 'SSH ended. Press Enter to close')
            }
            $sshProcess.Dispose()
        }
        foreach ($file in @($stopFile,$browserReadyFile)) {
            if ($file -and (Test-Path -LiteralPath $file)) { Remove-Item -LiteralPath $file -Force }
        }
    }
    return
}
$script:ownedConnections = New-Object Collections.ArrayList
function Disconnect-Owned([string]$profile = '') {
    foreach ($item in $script:ownedConnections) {
        if (($profile -eq '' -or $item.Profile -eq $profile) -and -not $item.Worker.HasExited) {
            [IO.File]::WriteAllText((Join-Path $store ('connection-' + $item.Connection + '.stop')),'disconnect')
        }
    }
}
Add-Type -AssemblyName System.Windows.Forms
Add-Type -AssemblyName System.Drawing
# BEGIN taskbar identity -- one of the package's two C# blocks (the other is in
# Install.ps1); tests/test_windows_launcher.py allows C# only inside them.
# Windows puts a window under the taskbar button of the app ID it carries.
# Without one this window counts as powershell.exe: a pinned "Windows
# PowerShell" lit up and the pinned DELFIN did not. One shell32 call that
# names this process; the shortcuts carry the same ID (Install.ps1).
$taskbarIdentity = 'DELFIN.SSHDashboard'
try {
    Add-Type -Namespace DelfinTaskbar -Name Window -MemberDefinition @'
[DllImport("shell32.dll", CharSet = CharSet.Unicode, PreserveSig = false)]
public static extern void SetCurrentProcessExplicitAppUserModelID(string appId);
'@
    [DelfinTaskbar.Window]::SetCurrentProcessExplicitAppUserModelID($taskbarIdentity)
} catch { }
# END taskbar identity
if ($GuiSmokeTest) {
    $store = Join-Path $PSScriptRoot 'smoke-state'
    $profilesFile = Join-Path $store 'profiles.json'
}
# One settings app per Windows login: a second start brings the first window
# to the front (WScript.Shell.AppActivate on its title) and ends.
$appMutex = $null
if (-not $GuiSmokeTest) {
    $created = $false
    $appMutex = [Threading.Mutex]::new($true, ('Local\DELFIN_Launcher_' + [Security.Principal.WindowsIdentity]::GetCurrent().User.Value), [ref]$created)
    if (-not $created) {
        $appMutex.Dispose()
        if (-not (New-Object -ComObject WScript.Shell).AppActivate('DELFIN - SSH Dashboard')) {
            [void][Windows.Forms.MessageBox]::Show('DELFIN is already running or starting. Use its existing settings window.','DELFIN')
        }
        return
    }
}
# The app's console window starts minimized (the shortcut's window style);
# an error here would close it unseen, so it is shown in a message box.
try {
    [Windows.Forms.Application]::EnableVisualStyles()
    $form = New-Object Windows.Forms.Form
    $form.Text = 'DELFIN - SSH Dashboard'
    $form.ShowInTaskbar = $true
    $form.ShowIcon = $true
    $form.BackColor = [Drawing.Color]::White
    $form.Font = New-Object Drawing.Font('Segoe UI',9)
    $form.StartPosition = 'CenterScreen'
    $form.FormBorderStyle = 'FixedSingle'
    $form.MaximizeBox = $false
    $form.Icon = New-Object Drawing.Icon((Join-Path $PSScriptRoot 'DELFIN.ico'))
    $tip = New-Object Windows.Forms.ToolTip
    $tip.AutoPopDelay = 15000

    # -- header: logo, name, Update app ------------------------------------------------------
    $logo = New-Object Windows.Forms.PictureBox
    $logo.Location = New-Object Drawing.Point(20,14)
    $logo.Size = New-Object Drawing.Size(60,60)
    $logo.SizeMode = 'Zoom'
    $logo.Image = [Drawing.Image]::FromFile((Join-Path $PSScriptRoot 'DELFIN_logo.png'))
    $form.Controls.Add($logo)
    $heading = New-Object Windows.Forms.Label
    $heading.Text = 'DELFIN'
    $heading.Font = New-Object Drawing.Font('Segoe UI',20,[Drawing.FontStyle]::Bold)
    $heading.ForeColor = [Drawing.Color]::FromArgb(0,80,110)
    $heading.Location = New-Object Drawing.Point(92,14)
    $heading.Size = New-Object Drawing.Size(300,38)
    $form.Controls.Add($heading)
    $subtitle = New-Object Windows.Forms.Label
    $subtitle.Text = 'Dashboard and agent on your servers'
    $subtitle.ForeColor = [Drawing.Color]::FromArgb(84,110,122)
    $subtitle.Location = New-Object Drawing.Point(95,52)
    $subtitle.Size = New-Object Drawing.Size(300,20)
    $form.Controls.Add($subtitle)
    # Update: the app the selected server's DELFIN carries (Mode Update).
    $updateButton = New-Object Windows.Forms.Button
    $updateButton.Text = 'Update app'
    $updateButton.Size = New-Object Drawing.Size(120,32)
    $updateButton.Location = New-Object Drawing.Point(460,22)
    $updateButton.UseVisualStyleBackColor = $true
    $tip.SetToolTip($updateButton, 'Get the newer DELFIN app from the selected server. Every file is checked before it is installed; saved connections stay.')
    $form.Controls.Add($updateButton)

    # -- the servers: the saved connections, one picked; New adds one ---------------------------
    $serverGroup = New-Object Windows.Forms.GroupBox
    $serverGroup.Text = 'Server'
    $serverGroup.Location = New-Object Drawing.Point(20,86)
    $serverGroup.Size = New-Object Drawing.Size(560,198)
    $form.Controls.Add($serverGroup)
    $addressLabel = New-Object Windows.Forms.Label
    $addressLabel.Text = 'Connections'
    $addressLabel.Location = New-Object Drawing.Point(14,28)
    $addressLabel.Size = New-Object Drawing.Size(130,22)
    $serverGroup.Controls.Add($addressLabel)
    $combo = New-Object Windows.Forms.ListBox
    $combo.Location = New-Object Drawing.Point(150,25)
    $combo.Size = New-Object Drawing.Size(290,84)
    $combo.IntegralHeight = $false
    $combo.DrawMode = 'OwnerDrawFixed'
    $combo.ItemHeight = 20
    $tip.SetToolTip($combo, 'Your saved connections (name@server). Double-click connects.')
    $serverGroup.Controls.Add($combo)
    $newButton = New-Object Windows.Forms.Button
    $newButton.Text = 'New...'
    $newButton.Location = New-Object Drawing.Point(452,24)
    $newButton.Size = New-Object Drawing.Size(93,28)
    $newButton.UseVisualStyleBackColor = $true
    $tip.SetToolTip($newButton, 'Add a connection: name@server (a Pi, a server, a cluster login node).')
    $serverGroup.Controls.Add($newButton)
    $removeButton = New-Object Windows.Forms.Button
    $removeButton.Text = 'Remove'
    $removeButton.Location = New-Object Drawing.Point(452,58)
    $removeButton.Size = New-Object Drawing.Size(93,28)
    $removeButton.UseVisualStyleBackColor = $true
    $tip.SetToolTip($removeButton, 'Takes the picked connection off this PC. Nothing on the server changes.')
    $serverGroup.Controls.Add($removeButton)
    $keepToggle = New-Object Windows.Forms.CheckBox
    $keepToggle.Text = 'Keep dashboard running after disconnect'
    $keepToggle.Checked = $true
    $keepToggle.Location = New-Object Drawing.Point(150,118)
    $keepToggle.Size = New-Object Drawing.Size(395,22)
    $tip.SetToolTip($keepToggle, 'The starting value of Keep dashboard in the dashboard (top right); that switch decides from then on.')
    $serverGroup.Controls.Add($keepToggle)
    $workingToggle = New-Object Windows.Forms.CheckBox
    $workingToggle.Text = 'Also open a working shell (Ctrl+B, then N)'
    $workingToggle.Location = New-Object Drawing.Point(150,144)
    $workingToggle.Size = New-Object Drawing.Size(395,22)
    $serverGroup.Controls.Add($workingToggle)
    $advancedLink = New-Object Windows.Forms.LinkLabel
    $advancedLink.Text = 'Advanced options'
    $advancedLink.Location = New-Object Drawing.Point(150,172)
    $advancedLink.Size = New-Object Drawing.Size(200,20)
    $serverGroup.Controls.Add($advancedLink)

    # -- advanced options (hidden until asked for) ---------------------------------------------
    $advancedGroup = New-Object Windows.Forms.GroupBox
    $advancedGroup.Text = 'Advanced options'
    $advancedGroup.Location = New-Object Drawing.Point(20,292)
    $advancedGroup.Size = New-Object Drawing.Size(560,150)
    $advancedGroup.Visible = $false
    $form.Controls.Add($advancedGroup)
    $fields = @{}
    $keys = @('Directory','Executable','Port')
    $labels = @('Working directory','DELFIN location','Starting port (0 = auto)')
    for ($i = 0; $i -lt $keys.Count; $i++) {
        $label = New-Object Windows.Forms.Label
        $label.Text = $labels[$i]
        $label.Location = New-Object Drawing.Point(14,(28 + $i*30))
        $label.Size = New-Object Drawing.Size(135,22)
        $advancedGroup.Controls.Add($label)
        $text = New-Object Windows.Forms.TextBox
        $text.Location = New-Object Drawing.Point(150,(25 + $i*30))
        $text.Size = New-Object Drawing.Size(395,24)
        $fields[$keys[$i]] = $text
        $advancedGroup.Controls.Add($text)
    }
    $fields.Port.Text = '0'
    $tip.SetToolTip($fields.Directory, 'Optional. Where the dashboard starts on the server; empty: the default.')
    $tip.SetToolTip($fields.Executable, 'Optional. A DELFIN checkout or Python environment on the server; empty: found by itself.')
    $rememberToggle = New-Object Windows.Forms.CheckBox
    $rememberToggle.Text = 'Remember login on this PC (SSH key)'
    $rememberToggle.Checked = $true
    $rememberToggle.Location = New-Object Drawing.Point(150,117)
    $rememberToggle.Size = New-Object Drawing.Size(395,22)
    $advancedGroup.Controls.Add($rememberToggle)

    # -- actions: Connect above Disconnect, the status beside them ------------------------------
    $connectButton = New-Object Windows.Forms.Button
    $connectButton.Text = 'Connect'
    $connectButton.Font = New-Object Drawing.Font('Segoe UI',10,[Drawing.FontStyle]::Bold)
    $connectButton.Size = New-Object Drawing.Size(200,40)
    $connectButton.UseVisualStyleBackColor = $true
    $form.Controls.Add($connectButton)
    $form.AcceptButton = $connectButton
    $disconnectButton = New-Object Windows.Forms.Button
    $disconnectButton.Text = 'Disconnect'
    $disconnectButton.Size = New-Object Drawing.Size(200,32)
    $disconnectButton.UseVisualStyleBackColor = $true
    $form.Controls.Add($disconnectButton)
    $moreButton = New-Object Windows.Forms.Button
    $moreButton.Text = ([string][char]0x22EF) + '  More'
    $moreButton.Size = New-Object Drawing.Size(110,32)
    $moreButton.UseVisualStyleBackColor = $true
    $tip.SetToolTip($moreButton, 'Stop the dashboard or all agents on the server, connect Claude Code.')
    $form.Controls.Add($moreButton)
    $script:connectionStatus = New-Object Windows.Forms.Label
    $script:connectionStatus.Size = New-Object Drawing.Size(340,44)
    $script:connectionStatus.Text = 'Not connected.'
    $form.Controls.Add($script:connectionStatus)
    $activeLabel = New-Object Windows.Forms.Label
    $activeLabel.ForeColor = [Drawing.Color]::FromArgb(84,110,122)
    $activeLabel.Size = New-Object Drawing.Size(340,20)
    $form.Controls.Add($activeLabel)
    $script:notice = ''
    $script:noticeUntil = [DateTime]::MinValue

    $moreMenu = New-Object Windows.Forms.ContextMenuStrip
    $stopDashboardItem = $moreMenu.Items.Add('Stop the dashboard on this server')
    $stopAgentsItem = $moreMenu.Items.Add('Stop all agents on this server')
    [void]$moreMenu.Items.Add((New-Object Windows.Forms.ToolStripSeparator))
    $claudeItem = $moreMenu.Items.Add('Connect Claude Code...')
    $stopDashboardItem.ToolTipText = 'Ends your dashboard there the way Ctrl+C does; agent sessions with Keep session on go on in the agent service.'
    $stopAgentsItem.ToolTipText = 'The emergency stop: ends every DELFIN agent of yours on that server (dashboards included). Cluster jobs keep running.'
    $claudeItem.ToolTipText = 'Once per PC: lets Claude Code on this PC use your DELFIN agent there (switch it on first in the dashboard: Settings > Claude Code access).'

    # -- state -----------------------------------------------------------------------------------
    try { $script:profiles = @(Read-Profiles) } catch { [void][Windows.Forms.MessageBox]::Show('Could not load connections: ' + $_.Exception.Message,'DELFIN'); return }
    $script:selectedId = $null
    #: An address added with New and not connected yet (saved by Connect).
    $script:pendingTarget = ''
    $script:activeShown = ''
    function Get-Typed { return ([string]$combo.SelectedItem).Trim() }
    function Find-Profile([string]$target) { return ($script:profiles | Where-Object { [string]$_.Target -eq $target } | Select-Object -First 1) }
    function Get-Active([string]$id) { return @($script:ownedConnections | Where-Object { -not $_.Worker.HasExited -and ($id -eq '' -or $_.Profile -eq $id) }) }
    function Fill-Combo([string]$select = '') {
        $combo.BeginUpdate()
        $combo.Items.Clear()
        foreach ($item in $script:profiles) { [void]$combo.Items.Add([string]$item.Target) }
        if ($script:pendingTarget -and -not $combo.Items.Contains($script:pendingTarget)) { [void]$combo.Items.Add($script:pendingTarget) }
        $combo.EndUpdate()
        $index = if ($select) { $combo.Items.IndexOf($select) } else { -1 }
        if ($index -lt 0 -and $combo.Items.Count -gt 0) { $index = 0 }
        if ($index -ge 0) { $combo.SelectedIndex = $index }
    }
    function Ask-NewTarget {
        # A small dialog for the address of a new connection; '' when cancelled.
        Add-Type -AssemblyName Microsoft.VisualBasic
        $value = [Microsoft.VisualBasic.Interaction]::InputBox('Address of the server, as name@host (for example jan@pi.example.org):', 'DELFIN - New connection', '')
        return ([string]$value).Trim()
    }
    function Show-Profile {
        # The saved settings of what is in the field, or a new connection's defaults.
        $p = Find-Profile (Get-Typed)
        if ($p) {
            $script:selectedId = $p.Id
            $fields.Directory.Text = [string]$p.Directory
            $fields.Executable.Text = [string]$p.Executable
            $fields.Port.Text = [string]$p.Port
            $workingToggle.Checked = [bool]$p.OpenWorkingTerminal
            $keepToggle.Checked = [bool]$p.KeepSession
            $rememberToggle.Checked = [bool]$p.RememberLogin
        } elseif ($script:selectedId) {
            $script:selectedId = $null
            foreach ($key in $keys) { $fields[$key].Text = '' }
            $fields.Port.Text = '0'
            $workingToggle.Checked = $false
            $keepToggle.Checked = $true
            $rememberToggle.Checked = $true
        }
        Update-Controls
    }
    function Save-Current {
        $target = Get-Typed
        $existing = Find-Profile $target
        $id = if ($existing) { $existing.Id } else { [guid]::NewGuid().ToString() }
        $port = 0
        if (-not [int]::TryParse($fields.Port.Text.Trim(), [ref]$port)) { throw 'Starting port: a number (0 = auto).' }
        $p = [pscustomobject]@{ Id=$id; Name=$target; Target=$target; Directory=$fields.Directory.Text.Trim(); Executable=$fields.Executable.Text.Trim(); Port=$port; KeepSession=$keepToggle.Checked; OpenWorkingTerminal=$workingToggle.Checked; RememberLogin=$rememberToggle.Checked }
        Check-Profile $p
        $script:profiles = @($script:profiles | Where-Object { $_.Id -ne $id }) + @($p)
        [void][IO.Directory]::CreateDirectory($store)
        ConvertTo-Json -InputObject @($script:profiles) | Set-Content -LiteralPath $profilesFile -Encoding UTF8
        $script:selectedId = $id
        if ($script:pendingTarget -eq $target) { $script:pendingTarget = '' }
        if (-not $combo.Items.Contains($target)) { [void]$combo.Items.Add($target) }
        return $id
    }
    function Remove-Current {
        # Takes the connection off this PC: its saved entry and an unused
        # invitation key. Nothing on the server changes; its owner revokes this
        # PC's key there (delfin-launcher-<name>).
        $p = Find-Profile (Get-Typed)
        if (-not $p) {
            # Added with New but never connected: only the list entry goes.
            if ($script:pendingTarget -and $script:pendingTarget -eq (Get-Typed)) { $script:pendingTarget = ''; Fill-Combo; Show-Profile; return }
            throw 'This address is not a saved connection.'
        }
        if (@(Get-Active $p.Id).Count) { throw 'Disconnect it first.' }
        $answer = [Windows.Forms.MessageBox]::Show(('Remove the saved connection ' + $p.Target + ' from this PC?' + [Environment]::NewLine + 'Nothing on the server changes.'), 'DELFIN', [Windows.Forms.MessageBoxButtons]::YesNo, [Windows.Forms.MessageBoxIcon]::Question)
        if ($answer -ne [Windows.Forms.DialogResult]::Yes) { return }
        $script:profiles = @($script:profiles | Where-Object { $_.Id -ne $p.Id })
        [void][IO.Directory]::CreateDirectory($store)
        ConvertTo-Json -InputObject @($script:profiles) | Set-Content -LiteralPath $profilesFile -Encoding UTF8
        $inviteKey = Join-Path $store ('invite-' + $p.Id + '.key')
        if (Test-Path -LiteralPath $inviteKey) { Remove-Item -LiteralPath $inviteKey -Force }
        $script:selectedId = $null
        Fill-Combo
        Show-Profile
        $script:notice = 'Saved connection removed from this PC.'
        $script:noticeUntil = [DateTime]::UtcNow.AddSeconds(6)
    }
    function Confirm-Action([string]$text) {
        return [Windows.Forms.MessageBox]::Show($text, 'DELFIN', [Windows.Forms.MessageBoxButtons]::OKCancel, [Windows.Forms.MessageBoxIcon]::Warning) -eq [Windows.Forms.DialogResult]::OK
    }
    function Run-Guarded([scriptblock]$action) {
        try { & $action } catch { [void][Windows.Forms.MessageBox]::Show($_.Exception.Message,'DELFIN') }
        Update-Controls
    }
    function Update-Controls {
        # Each control only when it can do something: Connect for an address
        # not connected yet, Disconnect for one that is, the server actions
        # for a valid address.
        $target = Get-Typed
        $valid = $target -match '^[A-Za-z0-9_.@:-]+$' -and $target.Contains('@')
        $p = Find-Profile $target
        $active = @(if ($p) { Get-Active $p.Id })
        $stopping = @($active | Where-Object { Test-Path -LiteralPath (Join-Path $store ('connection-' + $_.Connection + '.stop')) })
        $ready = @($active | Where-Object { Test-Path -LiteralPath (Join-Path $store ('connection-' + $_.Connection + '.browser-ready')) })
        $connectButton.Enabled = $valid -and $active.Count -eq 0
        $disconnectButton.Enabled = $active.Count -gt 0 -and $stopping.Count -eq 0
        $moreButton.Enabled = $valid
        $stopDashboardItem.Enabled = $valid -and $active.Count -eq 0
        $stopAgentsItem.Enabled = $valid
        $claudeItem.Enabled = $valid
        $removeButton.Enabled = [bool]$target -and $active.Count -eq 0
        $updateButton.Enabled = $valid
        foreach ($control in @($keepToggle,$workingToggle,$fields.Directory,$fields.Executable,$fields.Port,$rememberToggle)) { $control.Enabled = $active.Count -eq 0 }
        $status = if (-not $target) { 'Add a server with New...' }
                  elseif (-not $valid) { 'An address looks like name@server.' }
                  elseif ($stopping.Count) { 'Disconnecting...' }
                  elseif ($ready.Count) { 'Connected: the dashboard is open in your browser.' }
                  elseif ($active.Count) { 'Connecting... Password and OTP go into the SSH window (taskbar: SSH Dashboard). A new OTP for each question.' }
                  elseif ($p) { 'Not connected.' } else { 'A new connection: Connect saves it.' }
        if ([DateTime]::UtcNow -lt $script:noticeUntil) { $status = $script:notice }
        if ($script:connectionStatus.Text -ne $status) { $script:connectionStatus.Text = $status }
        $all = @(Get-Active '')
        $others = @($all | Where-Object { -not $p -or $_.Profile -ne $p.Id })
        $shown = (@($all | ForEach-Object { [string]$_.Profile }) | Sort-Object) -join ','
        if ($shown -ne $script:activeShown) { $script:activeShown = $shown; $combo.Invalidate() }
        $activeLabel.Text = if ($others.Count -eq 1) { '1 other connection is open.' } elseif ($others.Count -gt 1) { "$($others.Count) other connections are open." } else { '' }
    }

    # -- what the controls do ---------------------------------------------------------------------
    $combo.add_SelectedIndexChanged({ Show-Profile })
    $combo.add_DrawItem({
        param($sender, $e)
        # Each connection, with a green "connected" beside the open ones.
        $e.DrawBackground()
        if ($e.Index -lt 0) { return }
        $item = [string]$combo.Items[$e.Index]
        $selected = ($e.State -band [Windows.Forms.DrawItemState]::Selected) -ne 0
        $color = if ($selected) { [Drawing.SystemColors]::HighlightText } else { [Drawing.SystemColors]::WindowText }
        $bounds = $e.Bounds
        [Windows.Forms.TextRenderer]::DrawText($e.Graphics, $item, $combo.Font, (New-Object Drawing.Rectangle(($bounds.X + 4), $bounds.Y, ($bounds.Width - 90), $bounds.Height)), $color, [Windows.Forms.TextFormatFlags]'VerticalCenter, EndEllipsis')
        $saved = Find-Profile $item
        if ($saved -and @(Get-Active $saved.Id).Count) {
            $mark = if ($selected) { $color } else { [Drawing.Color]::FromArgb(46,125,50) }
            [Windows.Forms.TextRenderer]::DrawText($e.Graphics, ([string][char]0x25CF + ' connected'), $combo.Font, (New-Object Drawing.Rectangle(($bounds.Right - 88), $bounds.Y, 84, $bounds.Height)), $mark, [Windows.Forms.TextFormatFlags]'VerticalCenter, Right')
        }
        $e.DrawFocusRectangle()
    })
    $combo.add_DoubleClick({ if ($connectButton.Enabled) { $connectButton.PerformClick() } })
    $newButton.add_Click({
        $target = Ask-NewTarget
        if (-not $target) { return }
        if ($target -notmatch '^[A-Za-z0-9_.-]+@[A-Za-z0-9.-]+$') { [void][Windows.Forms.MessageBox]::Show('An address looks like name@server.','DELFIN'); return }
        if (-not (Find-Profile $target)) { $script:pendingTarget = $target }
        Fill-Combo $target
        Show-Profile
    })
    $advancedLink.add_LinkClicked({ Show-Advanced (-not $advancedGroup.Visible) })
    $connectButton.add_Click({ Run-Guarded {
        $id = Save-Current
        if (@(Get-Active $id).Count) { return }
        Start-Window 'Dashboard' $id ('SSH Dashboard - ' + (Get-Typed))
    } })
    $disconnectButton.add_Click({ Run-Guarded {
        $p = Find-Profile (Get-Typed)
        if ($p) { Disconnect-Owned $p.Id }
    } })
    $moreButton.add_Click({ $moreMenu.Show($moreButton, (New-Object Drawing.Point(0, $moreButton.Height))) })
    $stopDashboardItem.add_Click({ Run-Guarded {
        if (Confirm-Action ('Stop your dashboard on ' + (Get-Typed) + '?' + [Environment]::NewLine + 'Its windows end; agent sessions with Keep session on go on in the agent service.')) {
            $id = Save-Current; Start-Window 'StopDashboard' $id 'DELFIN - Stop dashboard'
        }
    } })
    $stopAgentsItem.add_Click({ Run-Guarded {
        if (Confirm-Action ('Stop ALL your DELFIN agents on ' + (Get-Typed) + '?' + [Environment]::NewLine + 'Every dashboard kernel and agent of yours there ends. Cluster jobs keep running.')) {
            $id = Save-Current; Start-Window 'StopAgents' $id 'DELFIN - Stop all agents'
        }
    } })
    $claudeItem.add_Click({ Run-Guarded { $id = Save-Current; Start-Window 'Claude' $id 'DELFIN - Connect Claude Code' } })
    $removeButton.add_Click({ Run-Guarded { Remove-Current } })
    $updateButton.add_Click({ Run-Guarded { $id = Save-Current; Start-Window 'Update' $id 'DELFIN - Update' } })

    function Show-Advanced([bool]$open) {
        $advancedGroup.Visible = $open
        $advancedLink.Text = if ($open) { 'Hide advanced options' } else { 'Advanced options' }
        $top = if ($open) { 450 } else { 296 }
        $connectButton.Location = New-Object Drawing.Point(20,$top)
        $disconnectButton.Location = New-Object Drawing.Point(20,($top + 48))
        $script:connectionStatus.Location = New-Object Drawing.Point(240,($top + 4))
        $moreButton.Location = New-Object Drawing.Point(240,($top + 48))
        $activeLabel.Location = New-Object Drawing.Point(360,($top + 54))
        $form.ClientSize = New-Object Drawing.Size(600,($top + 100))
    }
    $statusTimer = New-Object Windows.Forms.Timer
    $statusTimer.Interval = 500
    $statusTimer.add_Tick({ Update-Controls })
    $statusTimer.Start()
    # Closing the app ends its SSH windows; a dashboard kept on a server stays there.
    $form.add_FormClosing({ Disconnect-Owned; $statusTimer.Stop() })
    Fill-Combo
    $p0 = Find-Profile (Get-Typed)
    Show-Advanced ([bool]($p0 -and ($p0.Directory -or $p0.Executable -or [int]$p0.Port -ne 0)))
    Show-Profile
    if ($GuiSmokeTest) {
        $smokeTimer = New-Object Windows.Forms.Timer
        $smokeTimer.Interval = 500
        $smokeTimer.add_Tick({
            $smokeTimer.Stop()
            $report = @{ Visible=$form.Visible; ShowInTaskbar=$form.ShowInTaskbar; HasOwner=($null -ne $form.Owner); TopLevel=$form.TopLevel; HasIcon=($null -ne $form.Icon); Title=$form.Text }
            $report | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $PSScriptRoot 'gui-smoke.json') -Encoding UTF8
            $form.Close()
        })
        $form.add_Shown({ $smokeTimer.Start() })
    }
    try { [Windows.Forms.Application]::Run($form) } finally { $logo.Image.Dispose(); $form.Icon.Dispose(); $form.Dispose() }
} catch {
    [void][Windows.Forms.MessageBox]::Show($_.Exception.Message,'DELFIN startup failed',[Windows.Forms.MessageBoxButtons]::OK,[Windows.Forms.MessageBoxIcon]::Error)
    exit 1
} finally {
    if ($appMutex) { $appMutex.ReleaseMutex(); $appMutex.Dispose() }
}
