#!/usr/bin/env python3
"""
Descarga órbitas TROPOMI HCHO L2 (GES DISC) y guarda solo los píxeles útiles del dominio ARG30, con todo lo
necesario para aplicar después los kernels a CHIMERE (s5p_hcho_vs_chimere.py lee estos recortes en lugar de la URL).

Por órbita: píxeles dentro de lat -63..-17, lon -82..-45, qa_value > 0,5 y columna válida. Guarda en <salida>/<orbita>.npz:
  la, lo (f8), vc [molec cm-2] (f8), t_ms (f8, ms desde 2010-01-01 = time + delta_time), ps [Pa] (f8),
  itr (tropopausa TM5, índice de capa), a, b (coeficientes TM5, 34), ak, xa (N, 34, f4: kernel y a priori), qa (f4)
Se puede reanudar: saltea las órbitas que ya tienen recorte. La órbita completa se borra al terminar.

Uso: python s5p_bajar_recortes.py urls.txt carpeta_salida
"""
import os, sys, time, subprocess
import numpy as np
import netCDF4 as nc

urls, dout = sys.argv[1:3]
os.makedirs(dout, exist_ok=True)
TMP = os.path.join(dout, 'tmp'); os.makedirs(TMP, exist_ok=True)
MOL2MOLEC = 6.02214e19
log = open(os.path.join(dout, 'bajar.log'), 'a')
t0 = time.time()
lista = [u.strip() for u in open(urls) if u.strip()]
for io, u in enumerate(lista):
    nombre = os.path.basename(u)[:-3]
    fo = os.path.join(dout, nombre + '.npz')
    if os.path.exists(fo):
        continue
    f = os.path.join(TMP, os.path.basename(u))
    for intento in range(3):
        rc = subprocess.call(['curl', '-s', '-f', '-n', '-L', '-c', TMP + '/ck', '-b', TMP + '/ck', '-o', f, u])
        if rc == 0:
            break
        time.sleep(30)
    if rc != 0:
        print('FALLA descarga', u, file=log, flush=True); continue
    try:
        d = nc.Dataset(f)
        Pr = d['PRODUCT']; I = d['PRODUCT/SUPPORT_DATA/INPUT_DATA']; Dr = d['PRODUCT/SUPPORT_DATA/DETAILED_RESULTS']
        la = Pr['latitude'][0]; lo = Pr['longitude'][0]
        dom = (la > -63) & (la < -17) & (lo > -82) & (lo < -45)
        sl = np.where(dom.any(1))[0]
        out = None
        if sl.size:
            s0, s1 = sl.min(), sl.max() + 1
            qa = np.asarray(Pr['qa_value'][0, s0:s1], 'f4')
            vc = Pr['formaldehyde_tropospheric_vertical_column'][0, s0:s1]
            ok = (qa > 0.5) & ~np.ma.getmaskarray(vc) & dom[s0:s1]
            ii = np.where(ok)
            if ii[0].size:
                tref = float(Pr['time'][0]) * 1e3
                dtm = np.asarray(Pr['delta_time'][0, s0:s1], 'f8')
                if dtm.ndim == 1:
                    dtm = np.repeat(dtm[:, None], ok.shape[1], 1)
                ak = np.asarray(np.ma.filled(Dr['averaging_kernel'][0, s0:s1], np.nan), 'f4')[ii]
                xa = np.asarray(np.ma.filled(Dr['formaldehyde_profile_apriori'][0, s0:s1], np.nan), 'f4')[ii]
                out = dict(la=np.asarray(la[s0:s1], 'f8')[ii], lo=np.asarray(lo[s0:s1], 'f8')[ii],
                           vc=np.asarray(np.ma.filled(vc, np.nan), 'f8')[ii] * MOL2MOLEC,
                           t_ms=dtm[ii] + tref, ps=np.asarray(I['surface_pressure'][0, s0:s1], 'f8')[ii],
                           itr=np.asarray(I['tm5_tropopause_layer_index'][0, s0:s1])[ii],
                           a=np.asarray(I['tm5_constant_a'][0], 'f8'), b=np.asarray(I['tm5_constant_b'][0], 'f8'),
                           ak=ak, xa=xa, qa=qa[ii])
        d.close()
    except Exception as e:
        print('FALLA lectura', u, repr(e), file=log, flush=True); os.remove(f); continue
    os.remove(f)
    if out is None:
        out = dict(vacio=np.array(1))
    tmpo = fo + '.tmp.npz'; np.savez_compressed(tmpo, **out); os.replace(tmpo, fo)
    print('%3d/%d %s  píxeles %d  %.1f MB  %.0f s' % (io + 1, len(lista), nombre[20:35], out['vc'].size if 'vc' in out else 0,
                                                    os.path.getsize(fo) / 1e6, time.time() - t0), file=log, flush=True)
print('listo', urls, '%.0f s' % (time.time() - t0), file=log, flush=True)
