#!/usr/bin/env python3
"""
Arma el visor HTML autocontenido de CHIMERE ARG30, enero 2024: acoplado (MEGAN 3.2 en línea)
frente a camino B (MEGAN 3.2 offline por EMIS). Mismo estilo que el visor MEGAN 2024.

Uso: python armar_visor_ene.py visor_ene_datos.npz mask_contorno_ARG30.json megan_visor_v4.py salida.html \
       [YYYYMM:s5p_YYYYMM.npz:perfil_medio_hcho_YYYYMM.npz ...]   (comparación con TROPOMI, un argumento por mes)
"""
import base64, gzip, json, re, sys
import numpy as np

npz, mkj, megan_py, out = sys.argv[1:5]
Z = np.load(npz)
VARS = json.load(open(npz.replace('.npz', '_meta.json')))
ORD = {'emis': 0, 'conc': 1, 'col': 2, 'met': 3}
VARS.sort(key=lambda v: ORD[v['grupo']])   # sort estable: respeta el orden dentro de cada grupo
MK = json.load(open(mkj))
CSS = re.search(r'<style>(.*?)</style>', open(megan_py, encoding='utf-8').read(), re.S).group(1)


def b64gz(a):
    return base64.b64encode(gzip.compress(np.ascontiguousarray(a).tobytes(), 9)).decode('ascii')


def cuant_log(a):
    pos = a[np.isfinite(a) & (a > 0)]
    lmax = float(np.log10(pos.max())); lmin = max(float(np.log10(np.percentile(pos, 0.01))), lmax - 10)
    q = np.zeros(a.shape, np.uint16); ok = np.isfinite(a) & (a > 0)
    lv = np.clip((np.log10(np.where(ok, a, 1.0)) - lmin) / (lmax - lmin), 0, 1)
    q[ok] = np.round(lv[ok] * 65533 + 1).astype(np.uint16); q[~np.isfinite(a)] = 65535
    return q, lmin, lmax


def cuant_lin(a):
    ok = np.isfinite(a); lmin = float(a[ok].min()); lmax = float(a[ok].max())
    q = np.full(a.shape, 65535, np.uint16)
    q[ok] = np.round((a[ok] - lmin) / (lmax - lmin) * 65533 + 1).astype(np.uint16)
    return q, lmin, lmax


blobs = {'lat': b64gz(Z['lat'].astype(np.float32)), 'lon': b64gz(Z['lon'].astype(np.float32)),
         'mask': b64gz(Z['mask'].astype(np.uint8))}
meta_vars = []
for v in VARS:
    vid = v['id']
    runs = [r for r in ('B', 'on') if '%s_%s_dia' % (vid, r) in Z.files]
    allv = np.concatenate([np.concatenate([Z['%s_%s_dia' % (vid, r)].ravel(), Z['%s_%s_diur' % (vid, r)].ravel()]) for r in runs])
    lin = v['grupo'] == 'met' or np.nanmin(allv) < 0
    q, l0, l1 = (cuant_lin if lin else cuant_log)(allv)
    k = 0
    for r in runs:
        nd = Z['%s_%s_dia' % (vid, r)].size; nh = Z['%s_%s_diur' % (vid, r)].size
        blobs['%s_%s_dia' % (vid, r)] = b64gz(q[k:k + nd]); k += nd
        blobs['%s_%s_diur' % (vid, r)] = b64gz(q[k:k + nh]); k += nh
        blobs['%s_%s_hor' % (vid, r)] = b64gz(Z['%s_%s_hor' % (vid, r)].astype(np.float32))
    meta_vars.append(dict(v, q='lin' if lin else 'log', lmin=l0, lmax=l1, runs=runs))
    print('%-8s %-4s %s  %.4g – %.4g' % (vid, 'lin' if lin else 'log', runs, (l0 if lin else 10 ** l0), (l1 if lin else 10 ** l1)))

# comparación con TROPOMI: argumentos YYYYMM:s5p_YYYYMM.npz:perfil_medio_hcho_YYYYMM.npz (uno por mes)
MESES = {'01': 'enero', '02': 'febrero', '03': 'marzo', '04': 'abril', '05': 'mayo', '06': 'junio', '07': 'julio',
         '08': 'agosto', '09': 'septiembre', '10': 'octubre', '11': 'noviembre', '12': 'diciembre'}
CMPS = [a.split(':') for a in sys.argv[5:]]
meta_cmp = []
NORB = None
for spec in CMPS:
    ym, fs5p = spec[0], spec[1]; fpf = spec[2] if len(spec) > 2 else None
    T5 = np.load(fs5p); n = T5['n'].astype('f8'); norb = int(T5['norb']) if 'norb' in T5.files else 83
    if int(T5['orbitas']) < norb:
        NORB = (ym, int(T5['orbitas']), norb)
    with np.errstate(invalid='ignore', divide='ignore'):
        for k in ('sat', 'kB', 'kon', 'rB', 'ron'):     # media mensual ponderada por píxel
            mm = np.nansum(np.nan_to_num(T5[k].astype('f8')) * n, 0) / n.sum(0)
            blobs['cmp_%s_%s' % (ym, k)] = b64gz(np.where(n.sum(0) > 0, mm, np.nan).astype(np.float32))
    blobs['cmp_%s_n' % ym] = b64gz(n.sum(0).astype(np.float32))
    if fpf:
        PF = np.load(fpf)
        for r in ('B', 'on'):                  # uint16: ppb*2000 (resolución 0,0005 ppb, máx 32 ppb); hPa*50
            v = PF['hcho_ppb_' + r]; assert v.max() < 32
            blobs['prof_%s_%s' % (ym, r)] = b64gz(np.round(v * 2000).astype(np.uint16))
        blobs['prof_%s_p' % ym] = b64gz(np.round(PF['pres_hPa'] * 50).astype(np.uint16))
        if 'alt_km' in PF.files:              # km*2000 (resolución 0,5 m)
            blobs['prof_%s_z' % ym] = b64gz(np.round(PF['alt_km'] * 2000).astype(np.uint16))
    meta_cmp.append(dict(ym=ym, nombre=MESES[ym[4:]], norb=int(T5['orbitas']), ndias=int((n.sum((1, 2)) > 0).sum()), perfil=bool(fpf),
                         alt=bool(fpf) and 'alt_km' in np.load(fpf).files))
    print('TROPOMI %s: %d órbitas, %d días' % (ym, meta_cmp[-1]['norb'], meta_cmp[-1]['ndias']))
    if ym != '202401':
        continue
    # enero: además, variables diarias para el visor principal
    M = Z['mask'].astype(bool)
    def diaria(a):                         # media diaria de Argentina sobre las celdas con dato
        with np.errstate(invalid='ignore'):
            return np.array([np.nanmean(np.where(M, a[j], np.nan)) for j in range(31)], 'f4')
    nanD = np.full((24, 159, 79), np.nan, 'f4')
    SAT = [('S5P', 'TROPOMI', {'B': T5['sat']}, False),
           ('HCHOk', 'CHIMERE con kernel', {'B': T5['kB'], 'on': T5['kon']}, False),
           ('HCHOr', 'CHIMERE sin kernel', {'B': T5['rB'], 'on': T5['ron']}, False),
           ('SESGO', 'Sesgo: CHIMERE con kernel − TROPOMI', {'B': T5['kB'] - T5['sat'], 'on': T5['kon'] - T5['sat']}, True)]
    for vid, nom, dd, div in SAT:
        runs = list(dd)
        allv = np.concatenate([dd[r].ravel() for r in runs])
        lin = div or np.nanmin(allv) <= 0
        q, l0, l1 = (cuant_lin if lin else cuant_log)(allv)
        k = 0
        for r in runs:
            n_ = dd[r].size
            blobs['%s_%s_dia' % (vid, r)] = b64gz(q[k:k + n_]); k += n_
            blobs['%s_%s_diur' % (vid, r)] = b64gz(np.full(nanD.shape, 65535, np.uint16))
            blobs['%s_%s_hor' % (vid, r)] = b64gz(diaria(dd[r]))
        meta_vars.append(dict(id=vid, nombre=nom, unidad='10¹⁵ molec cm⁻²', grupo='sat', agg='media', diario=True,
                              div=div, q='lin' if lin else 'log', lmin=l0, lmax=l1, runs=runs))
        print('%-8s %-4s %s  %.4g – %.4g' % (vid, 'lin' if lin else 'log', runs, (l0 if lin else 10 ** l0), (l1 if lin else 10 ** l1)))
    dias = meta_cmp[-1]['ndias']; NORB_ENE = meta_cmp[-1]['norb']

META = dict(cmp=meta_cmp, NZ=20, R=159, C=79, ND=31, NH=744, OFF=-3, anio=2024, vars=meta_vars, lineas=MK['lineas'], region='Argentina')
datos = '\n'.join('<script type="application/octet-stream" id="b_%s">%s</script>' % (k, v) for k, v in blobs.items())
import os
T = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plantilla_ene.html'), encoding='utf-8').read()
html = (T.replace('/*__CSS__*/', CSS)
         .replace('/*__META__*/null', json.dumps(META, ensure_ascii=False))
         .replace('<!--__DATOS__-->', datos))
if meta_cmp:
    assert '82 órbitas' in html
    html = html.replace('82 órbitas', 'órbitas (%s)' % ', '.join('%d en %s' % (m['norb'], m['nombre']) for m in meta_cmp))
if NORB:
    for g in ('sat:"TROPOMI (columna de HCHO a la hora del paso)"',
              'sat:"TROPOMI y CHIMERE a la hora del paso (solo celdas y días con dato de TROPOMI)"'):
        html = html.replace(g, g[:-1] + ' — PRELIMINAR: %s %d/%d órbitas"' % NORB)
open(out, 'w', encoding='utf-8').write(html)
print('listo %s (%.1f MB)' % (out, os.path.getsize(out) / 1e6))
