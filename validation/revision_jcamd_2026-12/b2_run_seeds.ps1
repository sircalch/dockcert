$a=$PSScriptRoot
$vina='vina_1.2.7_win.exe'
foreach($seed in 42,1,2,3,4,5,6,7,8,9){
  $out="$a\analisis\_seeds\seed_$seed"
  New-Item -ItemType Directory -Force $out | Out-Null
  $env:VINA_SEED="$seed"
  "$(Get-Date -f s) inicio semilla $seed" | Add-Content "$a\analisis\b2_log.txt"
  python "$a\analisis\b2_astex_redock_seed.py" "$a\datos_astex\astex_diverse_set" $out --workers 6 --cpu 2 --vina $vina 2>&1 | Select-String -Pattern 'FAILED' | Add-Content "$a\analisis\b2_log.txt"
  "$(Get-Date -f s) fin semilla $seed" | Add-Content "$a\analisis\b2_log.txt"
}
"$(Get-Date -f s) TODAS LAS SEMILLAS TERMINADAS" | Add-Content "$a\analisis\b2_log.txt"
