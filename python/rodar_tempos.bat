@echo off
REM Mede o tempo serial x paralelo (2 e 4 processos). Cerca de 40 min.
REM Feche programas pesados e deixe o PC ligado.
cd /d %~dp0
call ..\venv\Scripts\activate.bat
python -m pip install -r requirements.txt
python experimentos\rodar_tudo.py --so-tempos
pause
