$ValidationDir = Join-Path $PSScriptRoot '..'
$a=$PSScriptRoot
$v='vina_1.2.7_win.exe'
$s="$ValidationDir\dude_screen.py"
foreach($t in 'PPARG','TP53','ESR1_ant'){
  python -u "$s" "$a\_litpcba\$t" "$a\_litpcba\$t\scores.csv" --workers 12 --vina "$v" *>> "$a\h2_log.txt"
}
'done' | Set-Content "$a\_litpcba\all_done.txt"
