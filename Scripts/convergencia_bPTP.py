#!/usr/bin/env python3
"""
convergencia_bPTP.py — Revisa la convergencia del MCMC de bPTP a partir de la traza
de verosimilitud que bPTP escribe junto a la partición (<prefijo>.PTPllh.txt).

Uso (desde mis_datos/):
  python3 paso5/convergencia_bPTP.py resultados_bPTP_16S resultados_bPTP_28Sa \
          resultados_bPTP_28Sb resultados_bPTP_COI --burnin 0.1

Para cada traza reporta, sobre la parte posterior al burn-in:
  - ESS (tamaño de muestra efectivo; > 200 es lo habitual para aceptar convergencia)
  - Geweke z (media del primer 10 % vs último 50 %; |z| < 2 = sin tendencia)
  - deriva: diferencia de medias entre la 1.ª y la 2.ª mitad, en desviaciones estándar
y guarda una figura (traza + media móvil + histograma) en PNG, PDF y SVG.
Salida: convergencia_bPTP/resumen_convergencia.tsv y convergencia_bPTP/<prefijo>_traza.*
"""
import argparse, glob, os, re, sys
import numpy as np


def leer_traza(prefijo):
    cands = [prefijo + ".PTPllh.txt", prefijo + "PTPllh.txt"] + glob.glob(prefijo + "*llh*.txt")
    ruta = next((c for c in cands if os.path.exists(c)), None)
    if ruta is None:
        return None, None
    vals = []
    for ln in open(ruta, errors="replace"):
        for x in re.split(r"[\s,;]+", ln.strip()):
            try:
                vals.append(float(x))
            except ValueError:
                pass
    return ruta, np.array(vals)


def ess(x):
    """ESS por autocorrelación (secuencia inicial positiva de Geyer)."""
    x = np.asarray(x, float); n = len(x)
    if n < 10 or np.var(x) == 0:
        return float("nan")
    x = x - x.mean()
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n] / (np.arange(n, 0, -1) * x.var())
    s = 0.0
    for k in range(1, n - 1, 2):
        par = ac[k] + ac[k + 1]
        if par < 0:
            break
        s += par
    return n / (1 + 2 * s)


def geweke(x, a=0.1, b=0.5):
    x = np.asarray(x, float); n = len(x)
    xa, xb = x[: int(a * n)], x[int((1 - b) * n):]
    def var_esp(y):   # varianza de la media corregida por autocorrelación
        e = ess(y)
        return y.var() / (e if e and e == e and e > 0 else len(y))
    den = np.sqrt(var_esp(xa) + var_esp(xb))
    return float((xa.mean() - xb.mean()) / den) if den > 0 else float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefijos", nargs="+", help="prefijo de salida de bPTP (lo que se pasó a -o)")
    ap.add_argument("--burnin", type=float, default=0.1)
    ap.add_argument("--salida", default="convergencia_bPTP")
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})

    filas = []
    for p in a.prefijos:
        ruta, v = leer_traza(p)
        nombre = os.path.basename(p.rstrip("/"))
        if v is None or len(v) < 20:
            print(f"[{nombre}] no encontré la traza (busqué {p}.PTPllh.txt)"); continue
        nb = int(len(v) * a.burnin); post = v[nb:]
        e = ess(post); z = geweke(post)
        h = len(post) // 2
        deriva = (post[h:].mean() - post[:h].mean()) / (post.std() or 1)
        ok = (e >= 200) and abs(z) < 2 and abs(deriva) < 0.5
        filas.append((nombre, len(v), nb, post.mean(), post.std(), e, z, deriva, "converge" if ok else "REVISAR"))
        print(f"[{nombre}] {len(v)} muestras (burn-in {nb}) | ESS {e:.0f} | Geweke z {z:+.2f} | "
              f"deriva {deriva:+.2f} DE -> {'converge' if ok else 'REVISAR'}   ({ruta})")

        fig, ax = plt.subplots(1, 2, figsize=(11, 3.6), gridspec_kw={"width_ratios": [3, 1]})
        it = np.arange(len(v))
        ax[0].plot(it, v, lw=0.6, color="#9aa5b1")
        if len(post) > 20:
            w = max(5, len(post) // 50)
            mm = np.convolve(post, np.ones(w) / w, mode="valid")
            ax[0].plot(it[nb + w - 1:], mm, lw=2, color="#2166ac", label=f"media móvil (ventana {w})")
        ax[0].axvspan(0, nb, color="#f4a582", alpha=0.3, label=f"burn-in ({a.burnin:.0%})")
        ax[0].set_xlabel("muestra del MCMC"); ax[0].set_ylabel("log-verosimilitud")
        ax[0].legend(frameon=False, fontsize=8, loc="lower right")
        for s in ("top", "right"):
            ax[0].spines[s].set_visible(False); ax[1].spines[s].set_visible(False)
        ax[1].hist(post, bins=40, orientation="horizontal", color="#2166ac", alpha=0.8)
        ax[1].set_xlabel("frecuencia"); ax[1].set_yticks([])
        fig.suptitle(f"{nombre}: ESS = {e:.0f}, Geweke z = {z:+.2f}", fontsize=10)
        fig.tight_layout()
        for ext in ("png", "pdf", "svg"):
            fig.savefig(os.path.join(a.salida, f"{nombre}_traza.{ext}"), dpi=300 if ext == "png" else None)
        plt.close(fig)

    with open(os.path.join(a.salida, "resumen_convergencia.tsv"), "w") as fh:
        fh.write("corrida\tmuestras\tburnin\tmedia_lnL\tDE_lnL\tESS\tGeweke_z\tderiva_DE\tveredicto\n")
        for f in filas:
            fh.write("\t".join(str(round(x, 3)) if isinstance(x, float) else str(x) for x in f) + "\n")
    print(f"\nTabla y figuras en {a.salida}/")


if __name__ == "__main__":
    main()
