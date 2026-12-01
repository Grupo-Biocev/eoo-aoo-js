// Porte em JavaScript do cálculo de EOO/AOO do go-iucn-eoo-aoo 0.2.0 (calculate.go, projection.go, hull.go,
// grid.go), para recalcular na página do mapa depois de excluir ou mover pontos. Mesmas regras: coordenadas
// únicas ordenadas por longitude e latitude; centro pela média esférica; LAEA local (até 80° do centro) ou CEA
// da IUCN (ESRI:54034) no elipsoide WGS84, pelas fórmulas do PROJ; casco convexo pela cadeia monótona com
// predicado de orientação exato; área planar como no GDAL; EOO nunca menor que a AOO; AOO em células de
// 2 km com a busca exata da origem por translação (amostrada 10×10 acima do limite de trabalho).
// O valor oficial continua sendo o do go-iucn-eoo-aoo; test_eoo_aoo_js.py compara este porte com ele.
(function (raiz) {
  'use strict';
  const MAX_PONTOS = 100000, LIMITE_TRABALHO = 25000000, CELULA = 2000, PASSOS = 10;
  // WGS84 e constantes do PROJ
  const A = 6378137, F = 1 / 298.257223563, ES = F * (2 - F), E = Math.sqrt(ES), ONE_ES = 1 - ES;
  const DEG_TO_RAD = 0.017453292519943296, EPS10 = 1e-10, MEIO_PI = Math.PI / 2;

  function qsfn(sinphi) {  // pj_qsfn
    const con = E * sinphi, div1 = 1.0 - con * con, div2 = 1.0 + con;
    return ONE_ES * (sinphi / div1 - (0.5 / E) * Math.log((1.0 - con) / div2));
  }
  function adjlon(l) {
    if (Math.abs(l) < Math.PI + 1e-12) return l;
    l += Math.PI;
    l -= 2 * Math.PI * Math.floor(l / (2 * Math.PI));
    return l - Math.PI;
  }
  function authset() {  // pj_authset
    const P00 = 0.33333333333333333333, P01 = 0.17222222222222222222, P02 = 0.10257936507936507936;
    const P10 = 0.06388888888888888888, P11 = 0.06640211640211640211, P20 = 0.01641501294219154443;
    let t = ES * ES;
    const apa = [ES * P00 + t * P01, t * P10, 0];
    t *= ES;
    apa[0] += t * P02; apa[1] += t * P11; apa[2] = t * P20;
    return apa;
  }
  const APA = authset();
  const authlat = (beta) => { const t = beta + beta; return beta + APA[0] * Math.sin(t) + APA[1] * Math.sin(t + t) + APA[2] * Math.sin(t + t + t); };
  const QP = qsfn(1.0);

  // +proj=laea +lat_0 +lon_0 +datum=WGS84 (PROJ laea.cpp, elipsoide)
  function laea(lon0, lat0) {
    const phi0 = lat0 * DEG_TO_RAD, lam0 = lon0 * DEG_TO_RAD, t = Math.abs(phi0);
    const modo = Math.abs(t - MEIO_PI) < EPS10 ? (phi0 < 0 ? 'S' : 'N') : Math.abs(t) < EPS10 ? 'EQ' : 'OB';
    let rq = 0, dd = 1, xmf = 1, ymf = 1, sinb1 = 0, cosb1 = 1;
    if (modo === 'EQ') { rq = Math.sqrt(0.5 * QP); dd = 1 / rq; xmf = 1; ymf = 0.5 * QP; }
    else if (modo === 'OB') {
      rq = Math.sqrt(0.5 * QP);
      const sinphi = Math.sin(phi0);
      sinb1 = qsfn(sinphi) / QP;
      cosb1 = Math.sqrt(1 - sinb1 * sinb1);
      dd = Math.cos(phi0) / (Math.sqrt(1 - ES * sinphi * sinphi) * rq * cosb1);
      xmf = rq; ymf = xmf / dd; xmf *= dd;
    }
    return {
      direta(lon, lat) {
        const lam = adjlon(lon * DEG_TO_RAD - lam0), phi = lat * DEG_TO_RAD;
        const coslam = Math.cos(lam), sinlam = Math.sin(lam), sinphi = Math.sin(phi);
        let q = qsfn(sinphi), sinb = 0, cosb = 0, b = 0, x, y;
        if (modo === 'OB' || modo === 'EQ') { sinb = q / QP; const c2 = 1 - sinb * sinb; cosb = c2 > 0 ? Math.sqrt(c2) : 0; }
        if (modo === 'OB') b = 1 + sinb1 * sinb + cosb1 * cosb * coslam;
        else if (modo === 'EQ') b = 1 + cosb * coslam;
        else if (modo === 'N') { b = MEIO_PI + phi; q = QP - q; }
        else { b = phi - MEIO_PI; q = QP + q; }
        if (Math.abs(b) < EPS10) throw new Error('ponto antípoda ao centro da LAEA');
        if (modo === 'OB') { b = Math.sqrt(2 / b); y = ymf * b * (cosb1 * sinb - sinb1 * cosb * coslam); x = xmf * b * cosb * sinlam; }
        else if (modo === 'EQ') { b = Math.sqrt(2 / (1 + cosb * coslam)); y = b * sinb * ymf; x = xmf * b * cosb * sinlam; }
        else if (q >= 1e-15) { b = Math.sqrt(q); x = b * sinlam; y = coslam * (modo === 'S' ? b : -b); }
        else { x = 0; y = 0; }
        return [A * x, A * y];
      },
      inversa(X, Y) {  // só para desenhar o casco
        if (modo !== 'OB' && modo !== 'EQ') return null;
        let x = X / A / dd, y = Y / A * dd;
        const rho = Math.hypot(x, y);
        if (rho < EPS10) return [lon0, lat0];
        let sCe = 2 * Math.asin(0.5 * rho / rq);
        const cCe = Math.cos(sCe); sCe = Math.sin(sCe);
        x *= sCe;
        const ab = cCe * sinb1 + y * sCe * cosb1 / rho;
        y = rho * cosb1 * cCe - y * sinb1 * sCe;
        return [(Math.atan2(x, y) + lam0) / DEG_TO_RAD, authlat(Math.asin(Math.max(-1, Math.min(1, ab)))) / DEG_TO_RAD];
      },
    };
  }
  // +proj=cea +lat_ts=0 +lon_0=0 +datum=WGS84 (ESRI:54034; k0 = 1)
  const cea = {
    direta: (lon, lat) => [A * adjlon(lon * DEG_TO_RAD), A * (0.5 * qsfn(Math.sin(lat * DEG_TO_RAD)))],
    inversa: (X, Y) => [X / A / DEG_TO_RAD, authlat(Math.asin(Math.max(-1, Math.min(1, 2 * (Y / A) / QP)))) / DEG_TO_RAD],
  };

  // projection.go
  function centroEsferico(p) {
    let x = 0, y = 0, z = 0;
    for (const [lon0, lat0] of p) {
      const lon = lon0 * Math.PI / 180, lat = lat0 * Math.PI / 180;
      x += Math.cos(lat) * Math.cos(lon);
      y += Math.cos(lat) * Math.sin(lon);
      z += Math.sin(lat);
    }
    if (Math.sqrt(x * x + y * y + z * z) / p.length < 1e-8) throw new Error('centro da projeção ambíguo (distribuição quase antípoda/global)');
    const c = [Math.atan2(y, x) * 180 / Math.PI, Math.atan2(z, Math.hypot(x, y)) * 180 / Math.PI];
    if (Math.abs(c[1]) > 89.999999999) c[0] = 0;
    return c;
  }
  function distanciaAngular([lon, lat], c) {
    const p1 = lat * Math.PI / 180, p2 = c[1] * Math.PI / 180;
    const d = Math.sin(p1) * Math.sin(p2) + Math.cos(p1) * Math.cos(p2) * Math.cos((lon - c[0]) * Math.PI / 180);
    return Math.acos(Math.max(-1, Math.min(1, d))) * 180 / Math.PI;
  }

  // hull.go: orientação exata (Shewchuk + aritmética racional exata com BigInt) e cadeia monótona
  const ERRO_ORIENT = (3 + 16 * 2 ** -53) * 2 ** -53;
  const vista = new DataView(new ArrayBuffer(8));
  function exato(v) {  // v × 2^1100 como BigInt (todo double finito é inteiro nessa escala)
    if (v === 0) return 0n;
    vista.setFloat64(0, v);
    const alto = vista.getUint32(0), baixo = vista.getUint32(4), expo = (alto >>> 20) & 0x7ff;
    let m = (BigInt(alto & 0xfffff) << 32n) | BigInt(baixo);
    let e = expo - 1075;
    if (expo === 0) e = -1074; else m |= 1n << 52n;
    m <<= BigInt(e + 1100);
    return alto >>> 31 ? -m : m;
  }
  function orientExata(o, a, b) {
    const ax = exato(a[0]) - exato(o[0]), ay = exato(a[1]) - exato(o[1]), bx = exato(b[0]) - exato(o[0]), by = exato(b[1]) - exato(o[1]);
    const d = ax * by - ay * bx;
    return d > 0n ? 1 : d < 0n ? -1 : 0;
  }
  function orient(o, a, b) {
    const l = (a[0] - o[0]) * (b[1] - o[1]), r = (a[1] - o[1]) * (b[0] - o[0]), det = l - r;
    if (Math.abs(det) > ERRO_ORIENT * (Math.abs(l) + Math.abs(r))) return det > 0 ? 1 : -1;
    return orientExata(o, a, b);
  }
  function cascoConvexo(pontos) {
    const p = pontos.slice().sort((u, v) => u[0] !== v[0] ? u[0] - v[0] : u[1] - v[1]);
    if (p.length < 3) return null;
    const l = [], u = [];
    for (const v of p) { while (l.length >= 2 && orient(l[l.length - 2], l[l.length - 1], v) <= 0) l.pop(); l.push(v); }
    for (let i = p.length - 1; i >= 0; i--) { const v = p[i]; while (u.length >= 2 && orient(u[u.length - 2], u[u.length - 1], v) <= 0) u.pop(); u.push(v); }
    const h = l.slice(0, -1).concat(u.slice(0, -1));
    return h.length < 3 ? null : h;
  }
  function areaPlanar(h) {  // OGRSimpleCurve::get_LinearArea no anel fechado do WKT
    const r = h.concat([h[0]]), n = r.length;
    let s = r[0][0] * (r[1][1] - r[n - 1][1]);
    for (let i = 1; i < n - 1; i++) s += r[i][0] * (r[i + 1][1] - r[i - 1][1]);
    s += r[n - 1][0] * (r[0][1] - r[n - 2][1]);
    return 0.5 * Math.abs(s);
  }

  // grid.go
  function fase(v, w) { v = v % w; if (v < 0) v += w; return v === w ? 0 : v; }
  const indice = (v, origem, w) => Math.floor((v - origem) / w);
  const chave = (c, r) => (c + 2097152) * 4194304 + (r + 2097152);
  function deslocamentosExatos(p, w, base, eixo) {
    const r = p.map((v) => fase(v[eixo] - base, w)).sort((a, b) => a - b), u = [];
    for (const v of r) if (!u.length || v !== u[u.length - 1]) u.push(v);
    const o = [0];
    for (let i = 0; i < u.length; i++) {
      const a = u[i];
      let b = u[(i + 1) % u.length];
      if (i === u.length - 1) b += w;
      if (b > a) o.push(fase(a + (b - a) / 2, w));
    }
    return o.sort((a, b) => a - b);
  }
  const deslocamentosAmostrados = (w, passos) => Array.from({length: passos}, (_, i) => i * w / passos);
  function transicoes(vals, base, w, desl) {
    const m = desl.length, ini = new Array(vals.length), ev = [];
    vals.forEach((v, i) => {
      const em = (j) => indice(v, base + desl[j], w);
      let cur = em(0), lo = 0;
      const ultimo = em(m - 1);
      ini[i] = cur;
      while (cur !== ultimo) {
        let a = 0, b = m - 1 - lo;  // sort.Search: menor k com em(lo+1+k) < cur
        while (a < b) { const h = (a + b) >> 1; if (em(lo + 1 + h) < cur) b = h; else a = h + 1; }
        const j = lo + 1 + a;
        cur = em(j); lo = j;
        ev.push({at: j, ponto: i, valor: cur});
      }
    });
    ev.sort((p, q) => p.at - q.at);  // estável, como sort.SliceStable
    return [ini, ev];
  }
  function plano(p, w, base, xs, ys) {
    const [iniX, evX] = transicoes(p.map((v) => v[0]), base[0], w, xs);
    const [iniY, evY] = transicoes(p.map((v) => v[1]), base[1], w, ys);
    return {xs, ys, iniX, evX, iniY, evY, trabalho: xs.length * (p.length + 2 * evY.length)};
  }
  function varrer(s) {
    const n = s.iniX.length, cols = s.iniX.slice(), contagem = new Map();
    let rows, melhor = n + 1, pior = 0, base = 0, bx = 0, by = 0, xe = 0;
    for (let xi = 0; xi < s.xs.length; xi++) {
      for (; xe < s.evX.length && s.evX[xe].at === xi; xe++) cols[s.evX[xe].ponto] = s.evX[xe].valor;
      rows = s.iniY.slice();
      contagem.clear();
      let occ = 0;
      for (let i = 0; i < n; i++) { const k = chave(cols[i], rows[i]), c = contagem.get(k) || 0; if (!c) occ++; contagem.set(k, c + 1); }
      let ye = 0;
      for (let yi = 0; yi < s.ys.length; yi++) {
        for (; ye < s.evY.length && s.evY[ye].at === yi; ye++) {
          const i = s.evY[ye].ponto, velho = chave(cols[i], rows[i]), c = contagem.get(velho) - 1;
          if (c === 0) { contagem.delete(velho); occ--; } else contagem.set(velho, c);
          rows[i] = s.evY[ye].valor;
          const k = chave(cols[i], rows[i]), d = contagem.get(k) || 0;
          if (!d) occ++;
          contagem.set(k, d + 1);
        }
        if (xi === 0 && yi === 0) base = occ;
        if (occ > pior) pior = occ;
        if (occ < melhor) { melhor = occ; bx = xi; by = yi; }
      }
    }
    return {melhor, pior, base, bx, by};
  }
  function grade(p) {
    const w = CELULA;
    let origem = [0, 0], modo = 'exact', s = plano(p, w, origem, deslocamentosExatos(p, w, 0, 0), deslocamentosExatos(p, w, 0, 1));
    let trabalhoExato = null;
    if (s.trabalho > LIMITE_TRABALHO) {
      modo = 'sampled'; trabalhoExato = s.trabalho;
      const o = deslocamentosAmostrados(w, PASSOS);
      s = plano(p, w, origem, o, o);
      if (s.trabalho > LIMITE_TRABALHO) throw new Error('busca amostrada da grade excede o limite de trabalho');
    }
    if (p.length === 1) { origem = [p[0][0] - w / 2, p[0][1] - w / 2]; s = plano(p, w, origem, [0], [0]); }
    const r = varrer(s);
    return {celulas: r.melhor, area_km2: r.melhor * w * w / 1e6, modo, garantia: modo === 'exact' ? 'translation_minimum' : 'tested_origins_minimum',
            celulas_max: r.pior, celulas_origem_base: p.length === 1 ? 1 : r.base, trabalho_exato: trabalhoExato,
            origem: [origem[0] + s.xs[r.bx], origem[1] + s.ys[r.by]]};
  }

  // calculate.go (Calculate) para um conjunto de [lon, lat] em WGS84
  function calcular(coords, projecao) {
    if (!coords.length || coords.length > MAX_PONTOS) throw new Error('esperado de 1 a ' + MAX_PONTOS + ' pontos');
    const unicos = new Map();
    for (let [x, y] of coords) {
      if (!Number.isFinite(x) || !Number.isFinite(y) || x < -180 || x > 180 || y < -90 || y > 90) throw new Error('coordenada fora do domínio');
      if (x === 180) x = -180;
      if (Math.abs(y) === 90) x = 0;
      x += 0; y += 0;  // -0 -> 0, como a chave de mapa do Go
      unicos.set(x + ',' + y, [x, y]);
    }
    const pts = [...unicos.values()].sort((a, b) => a[0] !== b[0] ? a[0] - b[0] : a[1] - b[1]);
    let proj, centro = null, distMax = 0;
    if (projecao === 'local-laea') {
      centro = centroEsferico(pts);
      for (const p of pts) distMax = Math.max(distMax, distanciaAngular(p, centro));
      if (distMax > 80) throw new Error('ponto a ' + distMax.toFixed(2) + '° do centro da LAEA; local-laea aceita no máximo 80°');
      proj = laea(Number(centro[0].toPrecision(15)), Number(centro[1].toPrecision(15)));  // +lon_0=%.15g
    } else if (projecao === 'iucn-cea') proj = cea;
    else throw new Error('projeção desconhecida: ' + projecao);
    const xy = pts.map(([lon, lat]) => proj.direta(lon, lat));
    for (const v of xy) if (!Number.isFinite(v[0]) || !Number.isFinite(v[1])) throw new Error('falha na projeção');
    const aoo = grade(xy);
    const r = {projecao, centro, coordenadas_unicas: pts.length, aoo_km2: aoo.area_km2, aoo_celulas: aoo.celulas, aoo_busca: aoo.garantia,
               grade: aoo.modo, celulas_max: aoo.celulas_max, celulas_origem_base: aoo.celulas_origem_base,
               eoo_km2: aoo.area_km2, eoo_bruto_km2: null, eoo_ajustado_aoo: true, casco: null};
    const h = pts.length < 3 ? null : cascoConvexo(xy);
    if (pts.length < 3) r.eoo_status = 'insufficient_unique_points';
    else if (!h) r.eoo_status = 'collinear';
    else {
      const area = areaPlanar(h) / 1e6;
      if (area < 1e-12) r.eoo_status = 'numerically_degenerate';
      else {
        r.eoo_status = 'ok'; r.eoo_bruto_km2 = area;
        if (area >= aoo.area_km2) { r.eoo_km2 = area; r.eoo_ajustado_aoo = false; }
        r.casco = desenharCasco(h, proj);
      }
    }
    return r;
  }
  // Casco em lon/lat para o mapa: arestas retas na projeção, densificadas (~64 por aresta) e desprojetadas.
  function desenharCasco(h, proj) {
    const anel = [];
    for (let i = 0; i < h.length; i++) {
      const a = h[i], b = h[(i + 1) % h.length];
      for (let k = 0; k < 64; k++) {
        const ll = proj.inversa(a[0] + (b[0] - a[0]) * k / 64, a[1] + (b[1] - a[1]) * k / 64);
        if (!ll) return null;
        if (anel.length) { const ant = anel[anel.length - 1][0]; while (ll[0] - ant > 180) ll[0] -= 360; while (ll[0] - ant < -180) ll[0] += 360; }
        anel.push(ll);
      }
    }
    anel.push(anel[0].slice());
    return {type: 'Polygon', coordinates: [anel]};
  }
  // Como o gerar_mapas.py / 04: modo principal; no erro, modo de reserva.
  function calcularEooAoo(coords, principal, reserva) {
    const erros = [];
    for (const modo of [...new Set([principal || 'local-laea', reserva || 'iucn-cea'])]) {
      try { return {...calcular(coords, modo), modo_reserva: modo !== (principal || 'local-laea'), erros_modo_principal: erros}; }
      catch (e) { erros.push(modo + ': ' + e.message); }
    }
    return {erro: erros.join('; ')};
  }
  const api = {calcular, calcularEooAoo};
  if (typeof module === 'object' && module.exports) module.exports = api; else raiz.EooAoo = api;
})(typeof self !== 'undefined' ? self : this);
