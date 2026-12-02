"""
Refaz todos os experimentos do artigo nesta máquina.

Etapas (cada resultado é salvo assim que fica pronto; se o script for
interrompido, rodar de novo continua de onde parou):

  1. Curvas L por continuação: SV e TV nos 3 casos e Huber nos 2 sintéticos
     com f_δ = 1%, 2,5%, 5%, 10% e 20%.
  2. Escolha de f_δ (menor erro relativo médio nos sintéticos) e curva L de
     Huber da Ponte do Poema com esse f_δ. Grava parametros_escolhidos.json.
  3. 10 inversões finais por caso e regularização (inicialização de Bouguer)
     e 10 inversões das duas sub-bacias com TV e inicialização uniforme.
  4. Tempo serial × paralelo (2 e 4 processos), 2 sementes por caso e
     regularização, rodado sozinho (sem outras inversões ao mesmo tempo).

Uso (a partir da pasta python/, com o venv ativo e `pip install -r requirements.txt`):

    python experimentos/rodar_tudo.py
    python experimentos/rodar_tudo.py --processos 4     (inversões simultâneas nas etapas 1 a 3)
    python experimentos/rodar_tudo.py --so-tempos       (só a etapa 4; exige as etapas 1 e 2 já feitas)

Saída em python/resultados/rerun/. Deixe o computador ligado e sem
suspender durante a execução (algumas horas).
"""

import os

# Uma thread de BLAS por processo: os processos já ocupam os núcleos.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse  # noqa: E402
import json  # noqa: E402
import platform  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from multiprocessing import get_context  # noqa: E402
from pathlib import Path  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RAIZ))

import numpy as np  # noqa: E402

from casos import kael  # noqa: E402
from experimentos import curva_l as cl  # noqa: E402

SAIDA = RAIZ / "resultados" / "rerun"
FRACOES = [0.01, 0.025, 0.05, 0.10, 0.20]
SINTETICOS = ["graben_isolado", "duas_subbacias"]
CUSTO = {"graben_isolado": 2, "duas_subbacias": 3, "ponte_do_poema": 1}
N_FINAIS = 10


def log(msg):
    linha = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(linha, flush=True)
    with open(SAIDA / "log.txt", "a", encoding="utf-8") as f:
        f.write(linha + "\n")


# ------------------------------------------------------------ curvas L
def _rodar_curva(tarefa):
    nome, caso, reg, lambdas, delta = tarefa
    pasta = SAIDA / "curva_l"
    t0 = time.time()
    partida = None
    for j in np.argsort(lambdas)[::-1]:          # continuação: do maior λ ao menor
        arq = pasta / f"{nome}_{j:02d}.npz"
        if arq.exists():
            partida = np.load(arq)["m"]
            continue
        r = cl.inverter(caso, reg, lambdas[j], delta, semente=0, modelo_partida=partida)
        np.savez(arq, lam=lambdas[j], delta=np.nan if delta is None else delta, **r)
        partida = r["m"]
    return nome, time.time() - t0


def _ler_curva(nome):
    arqs = sorted((SAIDA / "curva_l").glob(f"{nome}_[0-9][0-9].npz"))
    r = [np.load(a) for a in arqs]
    lam = np.array([float(x["lam"]) for x in r])
    pd = np.array([float(x["phi_d"]) for x in r])
    pr = np.array([float(x["phi_r"]) for x in r])
    i = cl.indice_canto(lam, pd, pr)
    return lam, pd, pr, i, [x["m"] for x in r]


def _rodar_pool(funcao, tarefas, processos, rotulo):
    t0 = time.time()
    with get_context("spawn").Pool(processos) as pool:
        for k, (nome, dt) in enumerate(pool.imap_unordered(funcao, tarefas), 1):
            log(f"{rotulo} {k}/{len(tarefas)}: {nome} ({dt:.0f} s; total {time.time() - t0:.0f} s)")


def etapa_curvas(processos):
    (SAIDA / "curva_l").mkdir(parents=True, exist_ok=True)
    tarefas = []
    for caso in kael.CASOS:
        for reg in ("sv", "tv"):
            tarefas.append((f"{caso}_{reg}", caso, reg,
                            cl.grade_lambdas(cl.centro_grade(caso, reg)), None))
    for caso in SINTETICOS:
        c = kael.carregar(caso)
        for f in FRACOES:
            d = cl.delta_huber(c, f)
            tarefas.append((f"{caso}_huber_d{f:g}", caso, "huber",
                            cl.grade_lambdas(cl.centro_grade(caso, "huber", d)), d))
    tarefas.sort(key=lambda t: -CUSTO[t[1]])
    log(f"Etapa 1: {len(tarefas)} curvas L ({len(tarefas) * 18} inversões)")
    _rodar_pool(_rodar_curva, tarefas, processos, "curva L")


def etapa_escolha():
    erros = {f: [] for f in FRACOES}
    calib = {}
    for caso in SINTETICOS:
        c = kael.carregar(caso)
        for f in FRACOES:
            lam, pd, pr, i, ms = _ler_curva(f"{caso}_huber_d{f:g}")
            e = float(np.sqrt(np.mean((ms[i] - c.modelo_verdadeiro) ** 2)))
            erros[f].append(e / c.modelo_verdadeiro.max())
            calib.setdefault(caso, {})[str(f)] = {"lam": float(lam[i]), "erro": e,
                                                  "delta": cl.delta_huber(c, f)}
    media = {f: float(np.mean(v)) for f, v in erros.items()}
    fd = min(media, key=media.get)
    log(f"Etapa 2: erro relativo médio por f_δ = {media} -> f_δ = {fd:g}")

    caso = "ponte_do_poema"
    c = kael.carregar(caso)
    d = cl.delta_huber(c, fd)
    nome = f"{caso}_huber_d{fd:g}"
    _rodar_curva((nome, caso, "huber", cl.grade_lambdas(cl.centro_grade(caso, "huber", d)), d))

    params = {}
    for caso in kael.CASOS:
        params[caso] = {}
        for reg in ("sv", "tv"):
            lam, pd, _, i, _ = _ler_curva(f"{caso}_{reg}")
            params[caso][reg] = {"lam": float(lam[i]), "phi_d_canto": float(pd[i])}
        d = cl.delta_huber(kael.carregar(caso), fd)
        lam, pd, _, i, _ = _ler_curva(f"{caso}_huber_d{fd:g}")
        params[caso]["huber"] = {"lam": float(lam[i]), "delta": d, "phi_d_canto": float(pd[i])}
    json.dump({"fdelta": fd, "erro_relativo_medio": {str(k): v for k, v in media.items()},
               "calibracao": calib, "params": params},
              open(SAIDA / "parametros_escolhidos.json", "w", encoding="utf-8"), indent=1)
    log(f"Etapa 2: parâmetros escolhidos: {json.dumps(params)}")
    return params


# ------------------------------------------------------------ inversões finais
def _rodar_final(tarefa):
    nome, caso, reg, lam, delta, semente, ini = tarefa
    arq = SAIDA / "final" / f"{nome}.npz"
    r = cl.inverter(caso, reg, lam, delta, semente=semente, inicializacao=ini)
    np.savez(arq, lam=lam, delta=np.nan if delta is None else delta, **r)
    return nome, r["tempo"]


def etapa_finais(params, processos):
    (SAIDA / "final").mkdir(parents=True, exist_ok=True)
    tarefas = []
    for caso, regs in params.items():
        for reg, p in regs.items():
            for s in range(N_FINAIS):
                tarefas.append((f"{caso}_{reg}_bouguer_s{s}", caso, reg, p["lam"], p.get("delta"), s, "bouguer"))
    p = params["duas_subbacias"]["tv"]
    for s in range(N_FINAIS):
        tarefas.append((f"duas_subbacias_tv_uniforme_s{s}", "duas_subbacias", "tv", p["lam"], None, s, "uniforme"))
    tarefas = [t for t in tarefas if not (SAIDA / "final" / f"{t[0]}.npz").exists()]
    tarefas.sort(key=lambda t: -CUSTO[t[1]])
    log(f"Etapa 3: {len(tarefas)} inversões finais")
    _rodar_pool(_rodar_final, tarefas, processos, "final")


# ------------------------------------------------------------ tempos
def etapa_tempos(params, n_sementes=2, lista_processos=(2, 4)):
    from gravinv.forward import estimativa_bouguer
    from gravinv.objetivo import FuncaoObjetivo
    from gravinv.pso_paralelo import executar_pso_paralelo
    from gravinv.pso_serial import ConfiguracaoPSO, executar_pso

    arq = SAIDA / "tempos.json"
    linhas = json.load(open(arq, encoding="utf-8")) if arq.exists() else []
    feitos = {(x["caso"], x["reg"], x["semente"]) for x in linhas}
    log("Etapa 4: tempos serial × paralelo (rode sem outros programas pesados abertos)")
    for caso, regs in params.items():
        c = kael.carregar(caso)
        m0 = estimativa_bouguer(c.modelo_direto, c.g_obs)
        for reg, p in regs.items():
            f = FuncaoObjetivo(c.modelo_direto, c.g_obs, reg, p["lam"], p.get("delta"))
            for s in range(n_sementes):
                if (caso, reg, s) in feitos:
                    continue
                cfg = ConfiguracaoPSO(c.limite_inferior, c.limite_superior, semente=s, modelo_inicial=m0)
                rs = executar_pso(f, cfg)
                linha = {"caso": caso, "reg": reg, "semente": s, "serial": rs.tempo_total}
                for n in lista_processos:
                    rp = executar_pso_paralelo(f, cfg, n_processos=n)
                    linha[f"paralelo_{n}"] = rp.tempo_total
                    linha[f"igual_{n}"] = bool(np.array_equal(rs.melhor_modelo, rp.melhor_modelo)
                                              and np.array_equal(rs.historico, rp.historico))
                linhas.append(linha)
                json.dump(linhas, open(arq, "w", encoding="utf-8"), indent=1)
                log(f"tempo {caso} {reg} semente {s}: " + ", ".join(
                    f"{k} = {v:.1f} s" for k, v in linha.items() if k.startswith(("serial", "paralelo"))))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--processos", type=int, default=os.cpu_count() or 2,
                   help="inversões simultâneas nas etapas 1 a 3 (padrão: núcleos lógicos)")
    p.add_argument("--so-tempos", action="store_true",
                   help="roda só a etapa 4, com os parâmetros já salvos em parametros_escolhidos.json")
    a = p.parse_args()
    SAIDA.mkdir(parents=True, exist_ok=True)
    info = {"plataforma": platform.platform(), "processador": platform.processor(),
            "nucleos_logicos": os.cpu_count(), "python": platform.python_version(),
            "numpy": np.__version__}
    json.dump(info, open(SAIDA / "maquina.json", "w", encoding="utf-8"), indent=1)
    log(f"Início. Máquina: {info}")
    t0 = time.time()
    if a.so_tempos:
        with open(SAIDA / "parametros_escolhidos.json", encoding="utf-8") as f:
            params = json.load(f)["params"]
    else:
        etapa_curvas(a.processos)
        params = etapa_escolha()
        etapa_finais(params, a.processos)
    etapa_tempos(params)
    log(f"FIM. Tempo total: {(time.time() - t0) / 3600:.2f} h")


if __name__ == "__main__":
    main()
