@echo off
REM Teste: inicializacao uniforme com 1000 particulas (duas sub-bacias, TV).
REM Cerca de 30 a 40 min. Deixe o PC ligado e evite programas pesados.
cd /d %~dp0
call ..\venv\Scripts\activate.bat
python experimentos\teste_particulas.py
pause
