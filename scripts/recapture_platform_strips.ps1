# Recapture the three platform strips used by the graphical abstract, at a
# device scale factor of 3, from the running application.
#
# Why this exists. The earlier captures in docs/figures_v4 are 1456 px wide.
# Placed at 172.8 mm in the figure that is 214 dpi, below the 300 dpi that
# journals ask for, and the small interface type prints soft. Rendering the
# same 1456 px layout at deviceScaleFactor 3 gives 4368 px: 642 dpi for the
# full-width header strip and 468 dpi for the two narrower bands.
#
# Why it is driven over the DevTools protocol rather than captured by hand:
#   * Headless Chrome renders the app in dark mode. Chrome's command-line
#     flags do not override this; CDP's Emulation.setEmulatedMedia does.
#   * The strips must show a loaded run. The app has no URL state, so a cold
#     page load lands on the PBPK tab with no outcomes. The run is loaded
#     through the app's own Runs tab, which reads the stored result rather
#     than recomputing it -- no stored run is written or changed.
#   * The crop boundaries are read from the elements' measured positions, so
#     the strips end on the application's own card borders instead of on
#     pixel rows guessed from a screenshot.
#
# Output: docs/figures_v5/strip_head.png, strip_banner.png, strip_tiles.png
#
# Usage:  the Shiny app must already be running.
#         .\scripts\recapture_platform_strips.ps1 -AppUrl http://127.0.0.1:4327

param(
  [string]$AppUrl  = 'http://127.0.0.1:4327',
  [string]$RunId   = 'c3c8bc700689',   # the stored run behind the figure
  [int]   $Port    = 9222,
  [int]   $Dpr     = 3,
  [int]   $Width   = 1456,
  [int]   $Height  = 1100
)

$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$dest = Join-Path $root 'docs\figures_v5'
$work = Join-Path $env:TEMP ('strip_capture_' + [guid]::NewGuid().ToString('N').Substring(0, 8))
New-Item -ItemType Directory -Force -Path $dest, $work | Out-Null

# ---------------------------------------------------------------- CDP client
function Connect-Cdp {
  param([string]$WsUrl)
  $ws = New-Object System.Net.WebSockets.ClientWebSocket
  $ws.ConnectAsync([Uri]$WsUrl, [System.Threading.CancellationToken]::None).GetAwaiter().GetResult()
  [pscustomobject]@{ Ws = $ws; Id = [ref]0 }
}
function Send-Cdp {
  param($Conn, [string]$Method, [hashtable]$Params = @{}, [int]$TimeoutSec = 90)
  $Conn.Id.Value++
  $msgId = $Conn.Id.Value
  $json  = @{ id = $msgId; method = $Method; params = $Params } | ConvertTo-Json -Depth 20 -Compress
  $bytes = [System.Text.Encoding]::UTF8.GetBytes($json)
  $ct    = [System.Threading.CancellationToken]::None
  $Conn.Ws.SendAsync((New-Object System.ArraySegment[byte] (,$bytes)),
                     [System.Net.WebSockets.WebSocketMessageType]::Text, $true, $ct).GetAwaiter().GetResult() | Out-Null
  $deadline = (Get-Date).AddSeconds($TimeoutSec)
  while ((Get-Date) -lt $deadline) {
    $sb = New-Object System.Text.StringBuilder
    do {
      $buf  = New-Object byte[] 65536
      $res  = $Conn.Ws.ReceiveAsync((New-Object System.ArraySegment[byte] (,$buf)), $ct).GetAwaiter().GetResult()
      [void]$sb.Append([System.Text.Encoding]::UTF8.GetString($buf, 0, $res.Count))
    } while (-not $res.EndOfMessage)
    $o = $sb.ToString() | ConvertFrom-Json
    if ($o.PSObject.Properties.Name -contains 'id' -and $o.id -eq $msgId) {
      if ($o.PSObject.Properties.Name -contains 'error') { throw "CDP $Method : $($o.error.message)" }
      return $o.result
    }
  }
  throw "CDP $Method timed out"
}
function Invoke-CdpJs {
  param($Conn, [string]$Js, [int]$TimeoutSec = 90)
  $r = Send-Cdp -Conn $Conn -Method 'Runtime.evaluate' -TimeoutSec $TimeoutSec -Params @{
    expression = "(async () => { $Js })()"; awaitPromise = $true; returnByValue = $true
  }
  if ($r.exceptionDetails) { throw "JS: $($r.exceptionDetails.exception.description)" }
  $r.result.value
}

# ------------------------------------------------------------------- browser
$chrome = @("$env:ProgramFiles\Google\Chrome\Application\chrome.exe",
            "${env:ProgramFiles(x86)}\Google\Chrome\Application\chrome.exe") |
          Where-Object { Test-Path $_ } | Select-Object -First 1
if (-not $chrome) { throw 'Chrome not found' }

$proc = Start-Process -FilePath $chrome -PassThru -WindowStyle Hidden -ArgumentList @(
  '--headless=new', '--disable-gpu', '--no-sandbox', '--hide-scrollbars',
  '--no-first-run', '--no-default-browser-check', '--disable-extensions',
  "--remote-debugging-port=$Port", "--user-data-dir=$work\profile",
  "--window-size=$Width,$Height", 'about:blank')

try {
  $ws = $null
  for ($i = 0; $i -lt 40 -and -not $ws; $i++) {
    Start-Sleep -Milliseconds 500
    try {
      $ws = (Invoke-RestMethod "http://127.0.0.1:$Port/json/list" -TimeoutSec 2 |
             Where-Object { $_.type -eq 'page' } | Select-Object -First 1).webSocketDebuggerUrl
    } catch { }
  }
  if (-not $ws) { throw 'Chrome did not open its debugging port' }

  $c = Connect-Cdp -WsUrl $ws
  Send-Cdp -Conn $c -Method 'Page.enable'    | Out-Null
  Send-Cdp -Conn $c -Method 'Runtime.enable' | Out-Null
  Send-Cdp -Conn $c -Method 'Emulation.setEmulatedMedia' -Params @{
    features = @(@{ name = 'prefers-color-scheme'; value = 'light' }) } | Out-Null
  Send-Cdp -Conn $c -Method 'Emulation.setDeviceMetricsOverride' -Params @{
    width = $Width; height = $Height; deviceScaleFactor = $Dpr; mobile = $false } | Out-Null
  Send-Cdp -Conn $c -Method 'Page.navigate' -Params @{ url = $AppUrl } | Out-Null
  Start-Sleep -Seconds 12

  # light theme, then the PBPK-PD-VD tab
  Invoke-CdpJs -Conn $c -Js @'
document.documentElement.setAttribute('data-bs-theme','light');
const a = Array.from(document.querySelectorAll('.navbar a.nav-link'))
               .find(x => x.innerText.trim() === 'PBPK-PD-VD Model');
if (!a) throw new Error('PBPK-PD-VD nav link not found');
a.click();
await new Promise(r => setTimeout(r, 4000));
return 'ok';
'@ | Out-Null

  # load the stored run through the app's Runs tab (read-only)
  Invoke-CdpJs -Conn $c -TimeoutSec 150 -Js @"
const RUN = '$RunId';
const tab = Array.from(document.querySelectorAll('a[data-bs-toggle="tab"], a[data-toggle="tab"]'))
                 .find(x => x.getAttribute('href') === '#tab-1592-3');
if (!tab) throw new Error('Runs tab not found');
tab.click();
await new Promise(r => setTimeout(r, 2500));
const sel = document.getElementById('vd_load_run');
if (sel && sel.selectize) { sel.selectize.addOption({value: RUN, label: RUN}); sel.selectize.setValue(RUN, false); }
Shiny.setInputValue('vd_load_run', RUN, {priority: 'event'});
await new Promise(r => setTimeout(r, 1500));
const btn = document.getElementById('vd_load_btn');
if (!btn) throw new Error('Load button not found');
if (btn.innerText.trim() !== 'Load') throw new Error('refusing to click ' + btn.innerText.trim());
btn.click();
await new Promise(r => setTimeout(r, 7000));
const back = Array.from(document.querySelectorAll('a[data-bs-toggle="tab"], a[data-toggle="tab"]'))
                  .find(x => x.getAttribute('href') === '#tab-1592-1');
if (back) back.click();
await new Promise(r => setTimeout(r, 4000));
document.documentElement.setAttribute('data-bs-theme','light');
await new Promise(r => setTimeout(r, 1500));
return 'ok';
"@ | Out-Null

  # refuse to ship a capture that is not the expected run
  $metrics = Invoke-CdpJs -Conn $c -Js @'
const t = document.querySelector('#tab-4558-2').innerText;
const i = t.indexOf('Rebound probability');
return i < 0 ? '' : t.slice(i, i + 260);
'@
  foreach ($want in '2.7%', '2.90 log10', '68%', '6.3 days') {
    if ($metrics -notlike "*$want*") { throw "run $RunId did not load: '$want' missing from the outcome strip" }
  }
  Write-Host "outcomes verified: 2.7% / 2.90 log10 / 68% / 6.3 days"

  # measure the bands in CSS pixels while the override is active
  $m = Invoke-CdpJs -Conn $c -Js @'
const R   = el => { const b = el.getBoundingClientRect(); return {t:b.top,b:b.bottom,l:b.left,r:b.right}; };
const vis = el => el && el.offsetParent !== null;
const pane = document.querySelector('#tab-4558-2');
const all  = Array.from(pane.querySelectorAll('*')).filter(vis);
let banner = null;
for (const e of all) { const t = (e.innerText||'').trim();
  if (t.indexOf('Showing:') === 0 && t.length < 300 &&
      (!banner || t.length < banner.innerText.trim().length)) banner = e; }
const need = ['Rebound probability','Viral load at end of treatment','Viral suppression','Time to negativity'];
let tiles = null;
for (const e of all) { const t = e.innerText || '';
  if (need.every(n => t.indexOf(n) >= 0) && t.length < 420 &&
      (!tiles || t.length < tiles.innerText.length)) tiles = e; }
const pills = Array.from(pane.querySelectorAll('.nav-underline')).filter(vis)[0];
if (!banner || !tiles || !pills) throw new Error('could not locate all three bands');
return JSON.stringify({pills: R(pills), banner: R(banner), tiles: R(tiles)});
'@ | ConvertFrom-Json

  $shot = Send-Cdp -Conn $c -Method 'Page.captureScreenshot' -TimeoutSec 180 -Params @{
    format = 'png'; captureBeyondViewport = $true }
  [System.IO.File]::WriteAllBytes("$work\capture.png", [Convert]::FromBase64String($shot.data))

  # cut the strips, converting CSS pixels to device pixels
  $r = @"
suppressPackageStartupMessages(library(png))
a <- readPNG('$($work -replace '\\','/')/capture.png')
cut <- function(t, b, l, r, out) {
  cr <- a[max(1,round(t)):round(b), max(1,round(l)):round(r), , drop = FALSE]
  writePNG(cr, file.path('$($dest -replace '\\','/')', out))
  cat(sprintf('%-18s %5d x %5d  %4.0f dpi at 172.8 mm\n', out, dim(cr)[2], dim(cr)[1],
              dim(cr)[2] * 25.4 / 172.8))
}
d <- $Dpr
cut(1,                      ($($m.pills.b)   + 8) * d, 1,                       $Width * d,        'strip_head.png')
cut(($($m.banner.t) - 1)*d, ($($m.banner.b)  + 1) * d, ($($m.banner.l) - 1)*d, ($($m.banner.r)+1)*d, 'strip_banner.png')
cut(($($m.tiles.t)  - 1)*d, ($($m.tiles.b)   + 1) * d, ($($m.tiles.l)  - 1)*d, ($($m.tiles.r) +1)*d, 'strip_tiles.png')
"@
  $rf = "$work\cut.R"
  [System.IO.File]::WriteAllText($rf, $r, (New-Object System.Text.UTF8Encoding($false)))
  & 'C:\Program Files\R\R-4.5.1\bin\Rscript.exe' $rf
}
finally {
  if ($proc -and -not $proc.HasExited) { Stop-Process -Id $proc.Id -Force -ErrorAction SilentlyContinue }
}

Write-Host "strips written to $dest"
Write-Host "now rebuild the figure: Rscript scripts/make_graphical_abstract_optionJ.R"
