const $ = (id) => document.getElementById(id);
const num = (id) => Number($(id).value);
const fmt = (x, d = 3) => (Number.isFinite(x) ? x.toFixed(d) : "—");
const PSI_PER_PA = 1 / 6894.757293,
  FT_PER_M = 3.280839895;
function bisect(fn, lo, hi, tol = 1e-9, max = 180) {
  let flo = fn(lo),
    fhi = fn(hi);
  if (!Number.isFinite(flo) || !Number.isFinite(fhi) || flo * fhi > 0)
    throw Error(
      "Bisection could not bracket: lo=" +
        lo +
        ", hi=" +
        hi +
        ", f(lo)=" +
        flo +
        ", f(hi)=" +
        fhi,
    );
  for (let i = 0; i < max; i++) {
    let mid = (lo + hi) / 2,
      fm = fn(mid);
    if (Math.abs(fm) < tol || hi - lo < tol * Math.max(1, mid)) return mid;
    if (flo * fm <= 0) {
      hi = mid;
      fhi = fm;
    } else {
      lo = mid;
      flo = fm;
    }
  }
  return (lo + hi) / 2;
}
function powerLawFanning(Re, n) {
  // Dodge–Metzner implicit relation: 1/sqrt(fF) = (4/n^0.75)log10(Re*fF^(1-n/2)) - 0.4/n^1.2
  const fn = (f) =>
    1 / Math.sqrt(f) -
    (4 / Math.pow(n, 0.75)) * Math.log10(Re * Math.pow(f, 1 - n / 2)) +
    0.4 / Math.pow(n, 1.2);
  return bisect(fn, 1e-5, 0.2, 1e-10, 250);
}
function solveModel(model, geom, rheo) {
  const { Q, A, Dhyd, H, Rm, L, rho, V } = geom;
  if (Q === 0)
    return { dp: 0, ecd: geom.mw, regime: "No circulation", f: 0, g: 0, re: 0 };
  const qprime = Q / (2 * Math.PI * Rm); // m2/s per circumferential width? m3/s divided by m = m2/s
  let gLam;
  if (model === "Bingham") {
    const mu = rheo.muPa,
      ty = rheo.tyPa;
    const flowAtG = (G) => {
      const tw = (G * H) / 2;
      if (tw <= ty) return 0;
      const B = ty / tw;
      return (
        ((G * Math.pow(H, 3)) / (12 * mu)) * (1 - 1.5 * B + 0.5 * B * B * B)
      );
    };
    let hi = 1;
    while (flowAtG(hi) < qprime && hi < 1e12) hi *= 2;
    gLam = bisect((G) => flowAtG(G) - qprime, 1e-12, hi, 1e-12, 220);
  } else {
    const K = rheo.KPa,
      n = rheo.n;
    const flowAtG = (G) =>
      ((2 * n) / (2 * n + 1)) *
      Math.pow(G / K, 1 / n) *
      Math.pow(H / 2, (2 * n + 1) / n);
    let hi = 1;
    while (flowAtG(hi) < qprime && hi < 1e12) hi *= 2;
    gLam = bisect((G) => flowAtG(G) - qprime, 1e-12, hi, 1e-12, 220);
  }
  // Wall shear rate and generalized Reynolds number for turbulent branch.
  let tauWall = (gLam * H) / 2,
    gammaWall;
  if (model === "Bingham")
    gammaWall = Math.max((tauWall - rheo.tyPa) / rheo.muPa, 1e-9);
  else gammaWall = Math.pow(Math.max(tauWall, 1e-12) / rheo.KPa, 1 / rheo.n);
  let muApp = tauWall / Math.max(gammaWall, 1e-9);
  let nT = model === "Bingham" ? 1 : rheo.n;
  let Re =
    (rho * V * Math.pow(Dhyd, nT)) /
    (muApp *
      Math.pow(V, Math.max(0, 1 - nT)) *
      Math.pow(8, Math.max(0, nT - 1)));
  // Practical turbulent branch with Dodge–Metzner; Re is explicitly an approximate generalized index here.
  let fF = powerLawFanning(Math.max(Re, 1800), nT),
    fD = 4 * fF;
  let gT = (fD * rho * V * V) / (2 * Dhyd);
  // Transition region is a transparent linear blend between laminar and turbulent gradients.
  let regime, G;
  if (Re < 1800) {
    regime = "Laminar";
    G = gLam;
  } else if (Re > 3000) {
    regime = "Turbulent (correlation)";
    G = gT;
  } else {
    regime = "Transitional (linear blend)";
    let w = (Re - 1800) / (3000 - 1800);
    G = gLam * (1 - w) + gT * w;
  }
  let dPa = G * L,
    dPsi = dPa * PSI_PER_PA;
  let ecd = geom.mw + dPsi / (0.052 * geom.tvd);
  return {
    dp: dPsi,
    ecd,
    regime,
    f: fD,
    re: Re,
    g: G,
    tauWall,
    gammaWall,
    muApp,
    gLam,
    gT,
  };
}
function calculate() {
  const err = $("error");
  err.hidden = true;
  try {
    let mw = num("mw"),
      qgpm = num("q"),
      dhIn = num("dh"),
      dpIn = num("dp"),
      tvdFt = num("tvd"),
      lenFt = num("len");
    let r600 = num("r600"),
      r300 = num("r300"),
      r3 = num("r3");
    if (
      [mw, qgpm, dhIn, dpIn, tvdFt, lenFt, r600, r300, r3].some(
        (x) => !Number.isFinite(x),
      )
    )
      throw Error("All inputs must be valid numbers.");
    if (
      mw <= 0 ||
      qgpm < 0 ||
      dhIn <= 0 ||
      dpIn <= 0 ||
      dhIn <= dpIn ||
      tvdFt <= 0 ||
      lenFt <= 0
    )
      throw Error(
        "Require MW > 0, Q ≥ 0, positive dimensions/depth/length, and hole ID > pipe OD.",
      );
    if (r300 <= 0 || r600 <= r300 || r3 < 0)
      throw Error("Require θ600 > θ300 > 0 and θ3 ≥ 0.");
    const inch = 0.0254,
      ft = 0.3048;
    let dh = dhIn * inch,
      dp = dpIn * inch,
      H = (dh - dp) / 2,
      Rm = (dh + dp) / 4;
    let A = (Math.PI / 4) * (dh * dh - dp * dp),
      Q = (qgpm * 0.003785411784) / 60,
      V = Q / A,
      Dhyd = dh - dp,
      L = lenFt * ft,
      rho = mw * 119.8264273;
    let geom = { A, Dhyd, H, Rm, Q, V, L, rho, mw, tvd: tvdFt };
    const pv = r600 - r300,
      yp = 2 * r300 - r600;
    if (pv <= 0 || yp < 0)
      throw Error(
        "Bingham fit invalid: PV must be positive and YP must be non-negative. Check rheometer readings.",
      );
    // 1 cP = 0.001 Pa.s; 1 lb/100ft2 = 0.4788026 Pa
    const bing = { muPa: pv * 0.001, tyPa: yp * 0.4788026, pv, yp };
    const n = 3.32 * Math.log10(r600 / r300),
      tau300 = r300 * 0.4788026,
      K = tau300 / Math.pow(511, n);
    if (!(n > 0 && n < 2 && K > 0))
      throw Error(
        "Power Law fit outside supported range: require 0 < n < 2 and K > 0. Check readings.",
      );
    const pl = { n, KPa: K };
    const b = solveModel("Bingham", geom, bing),
      p = solveModel("Power", geom, pl);
    $("results").hidden = false;
    $("metrics").innerHTML = [
      ["Annular velocity", fmt((V * 60) / ft, 2) + " ft/min"],
      ["Annular area", fmt(A * 1550.0031, 3) + " in²"],
      ["Hydraulic diameter", fmt(Dhyd / inch, 3) + " in"],
      ["Bingham PV / YP", fmt(pv, 2) + " cP / " + fmt(yp, 2) + " lb/100 ft²"],
      [
        "Power Law n / K",
        fmt(n, 4) + " / " + fmt(K / 0.4788026, 5) + " lbf·sⁿ/100 ft²",
      ],
      ["Bingham ECD", fmt(b.ecd, 3) + " ppg"],
      ["Power Law ECD", fmt(p.ecd, 3) + " ppg"],
      ["Bingham ΔPann", fmt(b.dp, 2) + " psi"],
      ["Power Law ΔPann", fmt(p.dp, 2) + " psi"],
    ]
      .map(
        ([k, v]) =>
          `<div class="metric"><span class="muted">${k}</span><b>${v}</b></div>`,
      )
      .join("");
    const rows = [
      ["Model", "Flow regime", "Re*", "Darcy f*", "ΔP ann (psi)", "ECD (ppg)"],
      [
        "Bingham Plastic",
        b.regime,
        fmt(b.re, 1),
        fmt(b.f, 5),
        fmt(b.dp, 2),
        fmt(b.ecd, 3),
      ],
      [
        "Power Law",
        p.regime,
        fmt(p.re, 1),
        fmt(p.f, 5),
        fmt(p.dp, 2),
        fmt(p.ecd, 3),
      ],
    ];
    $("comparison").innerHTML =
      "<table>" +
      rows
        .map(
          (r, i) =>
            "<tr>" +
            r
              .map((c) =>
                i === 0 ? "<th>" + c + "</th>" : "<td>" + c + "</td>",
              )
              .join("") +
            "</tr>",
        )
        .join("") +
      "</table><p class='muted'>* Generalized Reynolds number and friction factor are approximate in this educational implementation, especially for Bingham Plastic.</p>";
    $("trace").innerHTML = `<table>
 <tr><th>Intermediate quantity</th><th>Value</th><th>Unit</th></tr>
 <tr><td>Flow rate</td><td>${fmt(Q * 1000, 5)}</td><td>L/s</td></tr>
 <tr><td>Annular area</td><td>${fmt(A, 7)}</td><td>m²</td></tr>
 <tr><td>Annular velocity</td><td>${fmt(V, 5)}</td><td>m/s</td></tr>
 <tr><td>Slot gap H</td><td>${fmt(H, 5)}</td><td>m</td></tr>
 <tr><td>Mean radius Rm</td><td>${fmt(Rm, 5)}</td><td>m</td></tr>
 <tr><td>Bingham wall gradient (laminar)</td><td>${fmt(b.gLam, 3)}</td><td>Pa/m</td></tr>
 <tr><td>Power Law wall gradient (laminar)</td><td>${fmt(p.gLam, 3)}</td><td>Pa/m</td></tr>
 <tr><td>Power Law K</td><td>${fmt(K, 7)}</td><td>Pa·sⁿ</td></tr>
 <tr><td>Power Law flow index n</td><td>${fmt(n, 5)}</td><td>dimensionless</td></tr>
 </table>`;
    $("checks").innerHTML =
      `<p class="good">Input validation passed. ${qgpm === 0 ? "Zero-flow check: ECD equals static mud weight." : "Nonzero-flow calculation completed."}</p><p>Change Q to 0 gpm to verify ECD = ${fmt(mw, 3)} ppg. Increase Q and confirm pressure loss generally increases. Confirm final values independently before any engineering use.</p>`;
  } catch (e) {
    err.textContent = e.message;
    err.hidden = false;
    $("results").hidden = true;
  }
}
$("calc").addEventListener("click", calculate);
calculate();
