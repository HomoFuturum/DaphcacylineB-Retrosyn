@echo off
set GAUSS_EXEDIR=E:\RetrosynthesisContest\G16W
set GAUSS_SCRDIR=E:\RetrosynthesisContest\G16W\Scratch
set PATH=E:\RetrosynthesisContest\G16W;%PATH%
cd /d E:\RetrosynthesisContest
echo START %DATE% %TIME%
"E:\RetrosynthesisContest\G16W\g16.exe" "DaphcalycineB1_opt.gjf" "DaphcalycineB1_opt.out"
echo EXITCODE %ERRORLEVEL%
echo END %DATE% %TIME%
