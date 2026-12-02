"""
Teste: mais partículas resolvem o problema da inicialização uniforme?

Caso das duas sub-bacias, Variação Total, λ do artigo, PSO serial
(tempos comparáveis à coluna "Sequencial" da Tabela 4).

  - uniforme, K = 1000 partículas, sementes 0, 1 e 2  (o teste)
  - em torno de Bouguer, K = 300, semente 0            (referência de tempo
                                                        nas mesmas condições)

Referência já conhecida (artigo): uniforme com K = 300 deu Φ entre 0,34 e
0,59 e erro de profundidade de 0,86 a 1,07 km por execução; em torno de
Bouguer com K = 300 deu Φ entre 0,009 e 0,034 e erro de 0,11 a 0,23 km.

Uso (a partir da pasta python/, com o venv ativo):

    python experimentos/teste_particulas.py

Saída em python/resultados/teste_particulas/ (resumo.json e log.txt).
Se for interrompido, rodar de novo continua de onde parou.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))

import numpy as np  # noqa: E402

from casos import kael  # noqa: E402
from experimentos import curva_l as cl  # noqa: E402
from experimentos import parametros  # noqa: E402

SAIDA = RAIZ / "resultados" / "teste_particulas"
CASO = "duas_subbacias"
REG = "tv"
EXECUCOES = [
    ("uniforme_K1000_s0", "uniforme", 1000, 0),
    ("uniforme_K1000_s1", "uniforme", 1000, 1),
    ("uniforme_K1000_s2", "uniforme", 1000, 2),
    ("bouguer_K300_s0", "bouguer", 300, 0),
]


def log(msg):
    linha = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(linha, flush=True)
    with open(SAIDA / "log.txt", "a", encoding="utf-8") as f:
        f.write(linha + "\n")


def main():
    SAIDA.mkdir(parents=True, exist_ok=True)
    caso = kael.carregar(CASO)
    lam = parametros.LAMBDA[CASO][REG]
    log(f"Início: {CASO}, {REG}, λ = {lam:g}, PSO serial, 1000 iterações")
    resumo = []
    for nome, ini, k, semente in EXECUCOES:
        arq = SAIDA / f"{nome}.npz"
        if arq.exists():
            r = dict(np.load(arq))
            log(f"{nome}: já feito")
        else:
            log(f"{nome}: rodando ({ini}, K = {k}, semente {semente})...")
            r = cl.inverter(CASO, REG, lam, None, semente=semente,
                            inicializacao=ini, n_particulas=k)
            np.savez(arq, **r)
        erro = float(np.sqrt(np.mean((r["m"] - caso.modelo_verdadeiro) ** 2)))
        linha = {"execucao": nome, "inicializacao": ini, "particulas": k, "semente": semente,
                 "phi": float(r["phi"]), "phi_d": float(r["phi_d"]),
                 "erro_rms_km": erro, "tempo_s": float(r["tempo"])}
        resumo.append(linha)
        json.dump(resumo, open(SAIDA / "resumo.json", "w", encoding="utf-8"), indent=1)
        log(f"{nome}: Φ = {linha['phi']:.4f}, erro RMS = {erro:.3f} km, tempo = {linha['tempo_s']:.0f} s")
    log("FIM")


if __name__ == "__main__":
    main()
