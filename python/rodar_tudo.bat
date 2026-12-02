@echo off
REM Refaz todos os experimentos do artigo (algumas horas). Deixe o PC ligado.
cd /d %~dp0
call ..\venv\Scripts\activate.bat
python -m pip install -r requirements.txt
python experimentos\rodar_tudo.py
pause
