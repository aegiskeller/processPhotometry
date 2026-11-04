$ErrorActionPreference = 'Stop'

Set-Location $PSScriptRoot

$python = Join-Path $PSScriptRoot '.venv\Scripts\python.exe'
if (-not (Test-Path -LiteralPath $python)) {
    throw "Virtual environment not found at $python. Create it and install requirements_web.txt first."
}

Write-Host 'Starting Wombat Pipeline Web Interface...'
Write-Host 'Navigate to: http://localhost:5000'
Write-Host ''
Write-Host 'Press Ctrl+C to stop the server'
Write-Host ''

& $python (Join-Path $PSScriptRoot 'web_interface.py')