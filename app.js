/**
 * AlignDot — UI Controller, Interactive Dot Plot & DP Score Heatmap Renderers
 */
(() => {
  const { PRESETS, parseFasta, alignSequences, computeDotPlot } = window.AlignEngine;

  const MAX_LEN = 550; // Keeps real-time DP O(n*m) and Canvas smooth across desktop & mobile

  const state = {
    h1: "", s1: "",
    h2: "", s2: "",
    molType: "dna",
    result: null,
    dotData: null,
    dotBounds: null
  };

  const el = {
    btnLoadSample: document.getElementById("btnLoadSample"),
    presetSelect: document.getElementById("presetSelect"),
    typeBadge: document.getElementById("typeBadge"),
    len1Pill: document.getElementById("len1Pill"),
    len2Pill: document.getElementById("len2Pill"),
    seq1Input: document.getElementById("seq1Input"),
    seq2Input: document.getElementById("seq2Input"),
    seqAlert: document.getElementById("seqAlert"),
    algoSelect: document.getElementById("algoSelect"),
    molTypeSelect: document.getElementById("molTypeSelect"),
    dnaMatchWrap: document.getElementById("dnaMatchWrap"),
    dnaMismatchWrap: document.getElementById("dnaMismatchWrap"),
    matchScore: document.getElementById("matchScore"),
    mismatchScore: document.getElementById("mismatchScore"),
    gapOpen: document.getElementById("gapOpen"),
    gapExtend: document.getElementById("gapExtend"),
    dotWindow: document.getElementById("dotWindow"),
    dotWindowVal: document.getElementById("dotWindowVal"),
    dotThresh: document.getElementById("dotThresh"),
    dotThreshVal: document.getElementById("dotThreshVal"),
    chkShowPath: document.getElementById("chkShowPath"),
    chkShowRevComp: document.getElementById("chkShowRevComp"),
    revCompWrap: document.getElementById("revCompWrap"),
    btnAlign: document.getElementById("btnAlign"),
    kpiScore: document.getElementById("kpiScore"),
    kpiAlgoLabel: document.getElementById("kpiAlgoLabel"),
    kpiIdentity: document.getElementById("kpiIdentity"),
    kpiIdentCounts: document.getElementById("kpiIdentCounts"),
    kpiSimilarity: document.getElementById("kpiSimilarity"),
    kpiAlignSpan: document.getElementById("kpiAlignSpan"),
    kpiGaps: document.getElementById("kpiGaps"),
    kpiGapOpens: document.getElementById("kpiGapOpens"),
    dotCanvas: document.getElementById("dotCanvas"),
    dotTooltip: document.getElementById("dotTooltip"),
    dpCanvas: document.getElementById("dpCanvas"),
    matrixDimBadge: document.getElementById("matrixDimBadge"),
    alignmentView: document.getElementById("alignmentView"),
    btnExportPNG: document.getElementById("btnExportPNG"),
    btnExportCSV: document.getElementById("btnExportCSV"),
    btnExportFASTA: document.getElementById("btnExportFASTA")
  };

  function syncMolTypeUI() {
    const isProt = el.molTypeSelect.value === "protein";
    el.typeBadge.textContent = isProt ? "Protein (BLOSUM62)" : "DNA";
    el.dnaMatchWrap.classList.toggle("hidden", isProt);
    el.dnaMismatchWrap.classList.toggle("hidden", isProt);
    el.revCompWrap.classList.toggle("hidden", isProt);
  }

  function syncSliderLabels() {
    const w = parseInt(el.dotWindow.value, 10);
    let t = parseInt(el.dotThresh.value, 10);
    if (t > w) {
      t = w;
      el.dotThresh.value = String(t);
    }
    el.dotThresh.max = String(w);
    el.dotWindowVal.textContent = String(w);
    el.dotThreshVal.textContent = `${t} / ${w}`;
  }

  function loadPreset(key) {
    const p = PRESETS[key] || PRESETS.hbb_indel;
    el.molTypeSelect.value = p.molType;
    el.algoSelect.value = p.algo;
    el.gapOpen.value = p.molType === "protein" ? "-10" : "-3";
    el.gapExtend.value = p.molType === "protein" ? "-1" : "-1";
    el.dotWindow.value = String(p.window);
    el.dotThresh.max = String(p.window);
    el.dotThresh.value = String(p.threshold);

    el.seq1Input.value = `>${p.h1}\n${p.s1}`;
    el.seq2Input.value = `>${p.h2}\n${p.s2}`;
    syncMolTypeUI();
    syncSliderLabels();
    runAll();
  }

  function runAll() {
    const molType = el.molTypeSelect.value;
    state.molType = molType;

    const p1 = parseFasta(el.seq1Input.value, "Sekans_1", molType);
    const p2 = parseFasta(el.seq2Input.value, "Sekans_2", molType);
    const unit = molType === "protein" ? "aa" : "bp";

    el.len1Pill.textContent = `${p1.sequence.length} ${unit}`;
    el.len2Pill.textContent = `${p2.sequence.length} ${unit}`;

    if (p1.sequence.length < 3 || p2.sequence.length < 3) {
      el.seqAlert.textContent = `Her iki sekans en az 3 karakter uzunluğunda olmalıdır.`;
      el.seqAlert.classList.remove("hidden");
      return;
    }

    let s1 = p1.sequence;
    let s2 = p2.sequence;
    if (s1.length > MAX_LEN || s2.length > MAX_LEN) {
      s1 = s1.slice(0, MAX_LEN);
      s2 = s2.slice(0, MAX_LEN);
      el.seqAlert.textContent = `Hızlı etkileşim için sekanslar ilk ${MAX_LEN} ${unit} ile sınırlandırıldı.`;
      el.seqAlert.classList.remove("hidden");
    } else {
      el.seqAlert.classList.add("hidden");
    }

    state.h1 = p1.header; state.s1 = s1;
    state.h2 = p2.header; state.s2 = s2;

    const opts = {
      algo: el.algoSelect.value,
      molType,
      match: parseFloat(el.matchScore.value) || 2,
      mismatch: parseFloat(el.mismatchScore.value) || -1,
      gapOpen: Math.min(-0.5, parseFloat(el.gapOpen.value) || -3),
      gapExtend: Math.min(-0.5, parseFloat(el.gapExtend.value) || -1)
    };

    state.result = alignSequences(s1, s2, opts);
    state.dotData = computeDotPlot(
      s1, s2,
      parseInt(el.dotWindow.value, 10),
      parseInt(el.dotThresh.value, 10),
      molType === "dna" && el.chkShowRevComp.checked
    );

    renderKPIs(state.result);
    renderDotPlot(state.dotData, state.result);
    renderDPHeatmap(state.result);
    renderAlignmentView(state.result);
  }

  function renderKPIs(r) {
    el.kpiScore.textContent = String(Math.round(r.score * 10) / 10);
    el.kpiAlgoLabel.textContent = r.algo;
    el.kpiIdentity.textContent = `${r.identityPct.toFixed(1)}%`;
    el.kpiIdentCounts.textContent = `${r.matches} / ${r.alignedLen} pozisyon`;
    el.kpiSimilarity.textContent = `${r.similarityPct.toFixed(1)}%`;
    el.kpiAlignSpan.textContent = `S1:${r.start1}–${r.end1} · S2:${r.start2}–${r.end2}`;
    el.kpiGaps.textContent = `${r.gapPct.toFixed(1)}% (${r.gaps})`;
    el.kpiGapOpens.textContent = `${r.gapOpens} boşluk açılımı`;
    el.matrixDimBadge.textContent = `${r.rows} × ${r.cols}`;
  }

  function renderDotPlot(dot, res) {
    const canvas = el.dotCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#070b15";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 46, right: 16, top: 34, bottom: 38 };
    const size = Math.min(W - pad.left - pad.right, H - pad.top - pad.bottom);
    const n = state.s1.length;
    const m = state.s2.length;

    const xOf = (i) => pad.left + (i / Math.max(1, n - 1)) * size;
    const yOf = (j) => pad.top + (j / Math.max(1, m - 1)) * size;

    state.dotBounds = { pad, size, n, m };

    // Background grid
    ctx.fillStyle = "#0b1222";
    ctx.fillRect(pad.left, pad.top, size, size);

    ctx.strokeStyle = "#192642";
    ctx.lineWidth = 1;
    const ticks = 5;
    ctx.fillStyle = "#93a4c4";
    ctx.font = "9.5px Consolas, monospace";
    for (let t = 0; t <= ticks; t++) {
      const gx = pad.left + (t / ticks) * size;
      const gy = pad.top + (t / ticks) * size;
      ctx.beginPath(); ctx.moveTo(gx, pad.top); ctx.lineTo(gx, pad.top + size); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(pad.left, gy); ctx.lineTo(pad.left + size, gy); ctx.stroke();

      const lbl1 = Math.round(1 + (t / ticks) * (n - 1));
      const lbl2 = Math.round(1 + (t / ticks) * (m - 1));
      ctx.textAlign = "center";
      ctx.fillText(String(lbl1), gx, pad.top + size + 14);
      ctx.textAlign = "right";
      ctx.fillText(String(lbl2), pad.left - 6, gy + 3);
    }

    const dotR = Math.max(1.4, Math.min(3.0, size / Math.max(n, m) * 0.7));

    // Reverse-complement / inversion dots (violet)
    if (dot.revDots.length) {
      ctx.fillStyle = "rgba(167, 139, 250, 0.78)";
      for (const [i, j] of dot.revDots) {
        ctx.fillRect(xOf(i) - dotR / 2, yOf(j) - dotR / 2, dotR, dotR);
      }
    }

    // Forward matches (sky blue)
    ctx.fillStyle = "rgba(56, 189, 248, 0.9)";
    for (const [i, j] of dot.forwardDots) {
      ctx.fillRect(xOf(i) - dotR / 2, yOf(j) - dotR / 2, dotR, dotR);
    }

    // Optimal DP alignment traceback overlay (gold)
    if (el.chkShowPath.checked && res.path.length > 1) {
      ctx.save();
      ctx.strokeStyle = "#f59e0b";
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      res.path.forEach((pt, idx) => {
        const px = pad.left + (pt.i / Math.max(1, n)) * size;
        const py = pad.top + (pt.j / Math.max(1, m)) * size;
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.stroke();
      ctx.restore();
    }

    // Frame & labels
    ctx.strokeStyle = "#33476e";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, size, size);

    ctx.fillStyle = "#eaf0fb";
    ctx.font = "600 10px Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(`Sekans 1: ${state.h1.slice(0, 32)} (${n})`, pad.left + size / 2, H - 7);

    ctx.save();
    ctx.translate(13, pad.top + size / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(`Sekans 2: ${state.h2.slice(0, 28)} (${m})`, 0, 0);
    ctx.restore();

    // Top legend
    ctx.textAlign = "left";
    ctx.font = "600 9.5px Consolas, monospace";
    ctx.fillStyle = "#38bdf8"; ctx.fillText(`■ İleri (${dot.forwardDots.length})`, pad.left, 18);
    if (state.molType === "dna" && el.chkShowRevComp.checked) {
      ctx.fillStyle = "#a78bfa"; ctx.fillText(`■ İnversiyon (${dot.revDots.length})`, pad.left + 115, 18);
    }
    ctx.fillStyle = "#f59e0b";
    ctx.textAlign = "right";
    ctx.fillText(`w=${dot.w}, t=${dot.t}`, pad.left + size, 18);
  }

  function renderDPHeatmap(res) {
    const canvas = el.dpCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#070b15";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 46, right: 16, top: 34, bottom: 38 };
    const size = Math.min(W - pad.left - pad.right, H - pad.top - pad.bottom);

    const rows = res.rows;
    const cols = res.cols;
    let minV = Infinity, maxV = -Infinity;
    for (let k = 0; k < res.heat.length; k++) {
      const v = res.heat[k];
      if (v > -1e8) {
        if (v < minV) minV = v;
        if (v > maxV) maxV = v;
      }
    }
    if (!Number.isFinite(minV)) { minV = 0; maxV = 1; }
    const span = Math.max(1e-6, maxV - minV);

    // Render DP matrix efficiently via offscreen ImageData
    const off = document.createElement("canvas");
    off.width = rows; // X = seq1 (i)
    off.height = cols; // Y = seq2 (j)
    const octx = off.getContext("2d");
    const img = octx.createImageData(rows, cols);
    const data = img.data;

    for (let i = 0; i < rows; i++) {
      for (let j = 0; j < cols; j++) {
        const v = res.heat[i * cols + j];
        const norm = Math.max(0, Math.min(1, (v - minV) / span));
        // Viridis-inspired deep navy -> cyan -> amber palette
        const r = Math.round(12 + Math.pow(norm, 2.2) * 235);
        const g = Math.round(20 + Math.sin(norm * Math.PI * 0.85) * 185);
        const b = Math.round(45 + (1 - Math.abs(norm - 0.45) * 1.6) * 165);
        const pIdx = (j * rows + i) * 4;
        data[pIdx] = Math.max(0, Math.min(255, r));
        data[pIdx + 1] = Math.max(0, Math.min(255, g));
        data[pIdx + 2] = Math.max(0, Math.min(255, b));
        data[pIdx + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);

    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(off, pad.left, pad.top, size, size);

    // Traceback path overlay
    if (res.path.length > 1) {
      ctx.save();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 2.4;
      ctx.shadowColor = "rgba(0,0,0,0.8)";
      ctx.shadowBlur = 4;
      ctx.beginPath();
      res.path.forEach((pt, idx) => {
        const px = pad.left + (pt.i / Math.max(1, rows - 1)) * size;
        const py = pad.top + (pt.j / Math.max(1, cols - 1)) * size;
        if (idx === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      });
      ctx.stroke();
      ctx.restore();
    }

    ctx.strokeStyle = "#33476e";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, size, size);

    ctx.fillStyle = "#eaf0fb";
    ctx.font = "600 9.5px Consolas, monospace";
    ctx.textAlign = "left";
    ctx.fillText(`Min: ${minV.toFixed(0)}  Maks: ${maxV.toFixed(0)}`, pad.left, 18);
    ctx.textAlign = "right";
    ctx.fillStyle = "#ffffff";
    ctx.fillText("— Optimal Traceback", pad.left + size, 18);

    ctx.fillStyle = "#93a4c4";
    ctx.font = "600 10px Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("Sekans 1 (i)", pad.left + size / 2, H - 7);
    ctx.save();
    ctx.translate(13, pad.top + size / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText("Sekans 2 (j)", 0, 0);
    ctx.restore();
  }

  function renderAlignmentView(res) {
    if (!res.alignedLen) {
      el.alignmentView.innerHTML = `<div style="color:var(--muted);">Pozitif skorlu lokal hizalama bulunamadı.</div>`;
      return;
    }

    const blockWidth = 65;
    let pos1 = res.start1;
    let pos2 = res.start2;
    const blocks = [];

    for (let k = 0; k < res.alignedLen; k += blockWidth) {
      const a1 = res.aligned1.slice(k, k + blockWidth);
      const a2 = res.aligned2.slice(k, k + blockWidth);
      const m = res.midline.slice(k, k + blockWidth);

      const s1Start = pos1;
      const s2Start = pos2;
      let b1 = 0, b2 = 0;
      let line1 = "", lineMid = "", line2 = "";

      for (let c = 0; c < a1.length; c++) {
        const ch1 = a1[c], ch2 = a2[c], mc = m[c];
        if (ch1 !== "-") b1++;
        if (ch2 !== "-") b2++;

        let cls = "ch-mis";
        if (ch1 === "-" || ch2 === "-") cls = "ch-gap";
        else if (mc === "|") cls = "ch-match";
        else if (mc === ":") cls = "ch-sim";

        line1 += `<span class="${cls}">${ch1}</span>`;
        lineMid += `<span class="${cls}">${mc}</span>`;
        line2 += `<span class="${cls}">${ch2}</span>`;
      }

      pos1 += b1;
      pos2 += b2;
      const p1Label = String(s1Start).padStart(4, " ");
      const p2Label = String(s2Start).padStart(4, " ");
      const e1Label = b1 ? pos1 - 1 : s1Start;
      const e2Label = b2 ? pos2 - 1 : s2Start;

      blocks.push(
        `<div class="align-block">` +
        `<span class="lbl-seq">Seq1 ${p1Label} </span>${line1} <span class="lbl-seq">${e1Label}</span>\n` +
        `<span class="lbl-seq">          </span>${lineMid}\n` +
        `<span class="lbl-seq">Seq2 ${p2Label} </span>${line2} <span class="lbl-seq">${e2Label}</span>` +
        `</div>`
      );
    }

    el.alignmentView.innerHTML = blocks.join("");
  }

  // Interactive Hover on Dot Plot
  el.dotCanvas.addEventListener("mousemove", (evt) => {
    const b = state.dotBounds;
    if (!b || !state.s1 || !state.s2) return;
    const rect = el.dotCanvas.getBoundingClientRect();
    const mx = (evt.clientX - rect.left) * (el.dotCanvas.width / rect.width);
    const my = (evt.clientY - rect.top) * (el.dotCanvas.height / rect.height);

    if (mx < b.pad.left || mx > b.pad.left + b.size || my < b.pad.top || my > b.pad.top + b.size) {
      el.dotTooltip.classList.add("hidden");
      return;
    }

    const i = Math.max(0, Math.min(b.n - 1, Math.round(((mx - b.pad.left) / b.size) * (b.n - 1))));
    const j = Math.max(0, Math.min(b.m - 1, Math.round(((my - b.pad.top) / b.size) * (b.m - 1))));
    const w = state.dotData?.w || 5;
    const h = Math.floor(w / 2);
    const sub1 = state.s1.slice(Math.max(0, i - h), Math.min(b.n, i - h + w));
    const sub2 = state.s2.slice(Math.max(0, j - h), Math.min(b.m, j - h + w));

    el.dotTooltip.innerHTML = `
      <strong>Pozisyon (${i + 1}, ${j + 1})</strong><br>
      S1: ${sub1}<br>
      S2: ${sub2}
    `;
    el.dotTooltip.style.left = `${Math.min(rect.width - 190, Math.max(8, evt.clientX - rect.left + 12))}px`;
    el.dotTooltip.style.top = `${Math.max(8, evt.clientY - rect.top - 56)}px`;
    el.dotTooltip.classList.remove("hidden");
  });

  el.dotCanvas.addEventListener("mouseleave", () => {
    el.dotTooltip.classList.add("hidden");
  });

  function downloadFile(content, filename, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  function exportCSV() {
    const r = state.result;
    if (!r) return;
    let csv = `# Algorithm,${r.algo}\n# Score,${r.score}\n# Identity_Pct,${r.identityPct.toFixed(2)}\n# Similarity_Pct,${r.similarityPct.toFixed(2)}\n# Gap_Pct,${r.gapPct.toFixed(2)}\n`;
    csv += "Column,Seq1_Base,Match_Symbol,Seq2_Base\n";
    for (let k = 0; k < r.alignedLen; k++) {
      csv += `${k + 1},${r.aligned1[k]},"${r.midline[k]}",${r.aligned2[k]}\n`;
    }
    downloadFile(csv, `${state.h1.slice(0, 20)}_alignment.csv`, "text/csv;charset=utf-8");
  }

  function exportFASTA() {
    const r = state.result;
    if (!r) return;
    const wrap = (s) => (s.match(/.{1,70}/g) || []).join("\n");
    const fasta = `>${state.h1} range=${r.start1}-${r.end1} score=${r.score} identity=${r.identityPct.toFixed(1)}%\n${wrap(r.aligned1)}\n>${state.h2} range=${r.start2}-${r.end2}\n${wrap(r.aligned2)}\n`;
    downloadFile(fasta, `${state.h1.slice(0, 20)}_aligned.fasta`, "text/plain;charset=utf-8");
  }

  function exportPNG() {
    const link = document.createElement("a");
    link.download = `${state.h1.slice(0, 24)}_dotplot.png`;
    link.href = el.dotCanvas.toDataURL("image/png");
    document.body.appendChild(link);
    link.click();
    link.remove();
  }

  // Events
  el.btnLoadSample.addEventListener("click", () => loadPreset(el.presetSelect.value));
  el.presetSelect.addEventListener("change", () => loadPreset(el.presetSelect.value));
  el.molTypeSelect.addEventListener("change", () => { syncMolTypeUI(); runAll(); });
  el.algoSelect.addEventListener("change", runAll);
  el.dotWindow.addEventListener("input", () => { syncSliderLabels(); runAll(); });
  el.dotThresh.addEventListener("input", () => { syncSliderLabels(); runAll(); });
  el.chkShowPath.addEventListener("change", () => { if (state.dotData && state.result) renderDotPlot(state.dotData, state.result); });
  el.chkShowRevComp.addEventListener("change", runAll);
  el.btnAlign.addEventListener("click", runAll);
  el.btnExportCSV.addEventListener("click", exportCSV);
  el.btnExportFASTA.addEventListener("click", exportFASTA);
  el.btnExportPNG.addEventListener("click", exportPNG);

  // Initial load
  loadPreset("hbb_indel");
})();
