/**
 * AlignDot — Needleman-Wunsch / Smith-Waterman (Gotoh Affine Gap) & Dot Plot Engine
 * Includes exact NCBI BLOSUM62 protein substitution matrix and reverse-complement inversion scanner.
 */

const AlignEngine = (() => {
  const BLOSUM_ORDER = "ARNDCQEGHILKMFPSTWYV";
  const BLOSUM_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0], // A
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3], // R
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3], // N
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3], // D
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1], // C
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2], // Q
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2], // E
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3], // G
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3], // H
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3], // I
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1], // L
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2], // K
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1], // M
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1], // F
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2], // P
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2], // S
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0], // T
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3], // W
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1], // Y
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4]  // V
  ];

  const BLOSUM_INDEX = {};
  for (let i = 0; i < BLOSUM_ORDER.length; i++) BLOSUM_INDEX[BLOSUM_ORDER[i]] = i;

  const DNA_COMP = { A: "T", T: "A", U: "A", G: "C", C: "G", N: "N" };

  function parseFasta(raw, defaultName, molType) {
    const lines = String(raw || "").split(/\r?\n/);
    let header = defaultName;
    const body = [];
    for (const line of lines) {
      const t = line.trim();
      if (!t) continue;
      if (t.startsWith(">")) {
        if (!body.length) header = t.slice(1).trim() || header;
        continue;
      }
      body.push(t);
    }
    const upper = body.join("").toUpperCase().replace(/[\s0-9]/g, "");
    const regex = molType === "protein" ? /[^ACDEFGHIKLMNPQRSTVWY]/g : /[^ATGCNU]/g;
    let seq = upper.replace(regex, "");
    if (molType === "dna") seq = seq.replace(/U/g, "T");
    return { header, sequence: seq };
  }

  function reverseComplement(seq) {
    let out = "";
    for (let i = seq.length - 1; i >= 0; i--) out += DNA_COMP[seq[i]] || "N";
    return out;
  }

  function subScore(a, b, molType, match, mismatch) {
    if (molType === "protein") {
      const ia = BLOSUM_INDEX[a];
      const ib = BLOSUM_INDEX[b];
      if (ia !== undefined && ib !== undefined) return BLOSUM_ROWS[ia][ib];
      return a === b ? 4 : -2;
    }
    return a === b ? match : mismatch;
  }

  /**
   * Gotoh Affine-Gap Needleman-Wunsch (global) & Smith-Waterman (local)
   * Gap of length k has total penalty: gapOpen + (k - 1) * gapExtend (both negative).
   */
  function alignSequences(seq1, seq2, opts) {
    const n = seq1.length;
    const m = seq2.length;
    const isLocal = opts.algo === "sw";
    const molType = opts.molType || "dna";
    const match = opts.match ?? 2;
    const mismatch = opts.mismatch ?? -1;
    const go = opts.gapOpen ?? -3;
    const ge = opts.gapExtend ?? -1;

    const NEG_INF = -1e9;
    const cols = m + 1;
    const size = (n + 1) * cols;

    // Flat typed arrays for high speed and low memory
    const M  = new Float32Array(size);
    const Ix = new Float32Array(size); // gap in seq2 (vertical move i-1 -> i)
    const Iy = new Float32Array(size); // gap in seq1 (horizontal move j-1 -> j)
    const trM  = new Uint8Array(size); // 0=stop, 1=from M, 2=from Ix, 3=from Iy
    const trIx = new Uint8Array(size); // 1=open from M, 2=extend Ix, 3=open from Iy
    const trIy = new Uint8Array(size); // 1=open from M, 2=open from Ix, 3=extend Iy

    // Best score matrix for heatmap visualization
    const heat = new Float32Array(size);

    M.fill(NEG_INF);
    Ix.fill(NEG_INF);
    Iy.fill(NEG_INF);
    M[0] = 0;

    if (isLocal) {
      for (let i = 1; i <= n; i++) M[i * cols] = 0;
      for (let j = 1; j <= m; j++) M[j] = 0;
    } else {
      for (let i = 1; i <= n; i++) {
        Ix[i * cols] = go + (i - 1) * ge;
        trIx[i * cols] = i === 1 ? 1 : 2;
        heat[i * cols] = Ix[i * cols];
      }
      for (let j = 1; j <= m; j++) {
        Iy[j] = go + (j - 1) * ge;
        trIy[j] = j === 1 ? 1 : 3;
        heat[j] = Iy[j];
      }
    }

    let bestScore = isLocal ? 0 : NEG_INF;
    let bestI = isLocal ? 0 : n;
    let bestJ = isLocal ? 0 : m;
    let bestState = 1; // 1=M, 2=Ix, 3=Iy

    for (let i = 1; i <= n; i++) {
      const a = seq1[i - 1];
      const rowOff = i * cols;
      const prevOff = (i - 1) * cols;

      for (let j = 1; j <= m; j++) {
        const b = seq2[j - 1];
        const idx = rowOff + j;
        const s = subScore(a, b, molType, match, mismatch);

        // Ix: consume seq1[i-1], gap in seq2
        const ixFromM  = M[prevOff + j] + go;
        const ixFromIx = Ix[prevOff + j] + ge;
        const ixFromIy = Iy[prevOff + j] + go;
        let vIx = ixFromM, pIx = 1;
        if (ixFromIx > vIx) { vIx = ixFromIx; pIx = 2; }
        if (ixFromIy > vIx) { vIx = ixFromIy; pIx = 3; }
        Ix[idx] = vIx;
        trIx[idx] = pIx;

        // Iy: consume seq2[j-1], gap in seq1
        const iyFromM  = M[rowOff + j - 1] + go;
        const iyFromIy = Iy[rowOff + j - 1] + ge;
        const iyFromIx = Ix[rowOff + j - 1] + go;
        let vIy = iyFromM, pIy = 1;
        if (iyFromIy > vIy) { vIy = iyFromIy; pIy = 3; }
        if (iyFromIx > vIy) { vIy = iyFromIx; pIy = 2; }
        Iy[idx] = vIy;
        trIy[idx] = pIy;

        // M: align seq1[i-1] with seq2[j-1]
        const diag = prevOff + j - 1;
        let bestPrev = M[diag], pM = 1;
        if (Ix[diag] > bestPrev) { bestPrev = Ix[diag]; pM = 2; }
        if (Iy[diag] > bestPrev) { bestPrev = Iy[diag]; pM = 3; }
        let vM = bestPrev + s;

        if (isLocal && vM <= 0) {
          vM = 0;
          pM = 0;
        }
        M[idx] = vM;
        trM[idx] = pM;

        const cellMax = Math.max(vM, vIx, vIy, isLocal ? 0 : NEG_INF);
        heat[idx] = cellMax;

        if (isLocal && vM > bestScore) {
          bestScore = vM;
          bestI = i;
          bestJ = j;
          bestState = 1;
        }
      }
    }

    if (!isLocal) {
      const endIdx = n * cols + m;
      bestScore = M[endIdx];
      bestState = 1;
      if (Ix[endIdx] > bestScore) { bestScore = Ix[endIdx]; bestState = 2; }
      if (Iy[endIdx] > bestScore) { bestScore = Iy[endIdx]; bestState = 3; }
    }

    // Traceback
    const aln1 = [];
    const aln2 = [];
    const mid = [];
    const path = [];

    let i = bestI;
    let j = bestJ;
    let st = bestState;

    while (i > 0 || j > 0) {
      const idx = i * cols + j;
      if (isLocal && st === 1 && M[idx] <= 0) break;
      if (isLocal && i === 0 && j === 0) break;

      path.push({ i, j });

      if (st === 1) {
        const prevSt = trM[idx];
        if (prevSt === 0) break;
        const c1 = seq1[i - 1];
        const c2 = seq2[j - 1];
        aln1.push(c1);
        aln2.push(c2);
        if (c1 === c2) mid.push("|");
        else if (molType === "protein" && subScore(c1, c2, molType, match, mismatch) > 0) mid.push(":");
        else mid.push(".");
        i--;
        j--;
        st = prevSt;
      } else if (st === 2) {
        const prevSt = trIx[idx];
        aln1.push(seq1[i - 1]);
        aln2.push("-");
        mid.push(" ");
        i--;
        st = prevSt;
      } else {
        const prevSt = trIy[idx];
        aln1.push("-");
        aln2.push(seq2[j - 1]);
        mid.push(" ");
        j--;
        st = prevSt;
      }
    }
    path.push({ i, j });

    aln1.reverse();
    aln2.reverse();
    mid.reverse();
    path.reverse();

    const aligned1 = aln1.join("");
    const aligned2 = aln2.join("");
    const midline = mid.join("");

    // Summary stats
    let matches = 0, similarities = 0, gaps = 0, gapOpens = 0;
    let inGap1 = false, inGap2 = false;
    for (let k = 0; k < aligned1.length; k++) {
      const c1 = aligned1[k];
      const c2 = aligned2[k];
      if (c1 === "-" || c2 === "-") {
        gaps++;
        if (c1 === "-") {
          if (!inGap1) { gapOpens++; inGap1 = true; }
          inGap2 = false;
        } else {
          if (!inGap2) { gapOpens++; inGap2 = true; }
          inGap1 = false;
        }
      } else {
        inGap1 = false; inGap2 = false;
        if (c1 === c2) { matches++; similarities++; }
        else if (midline[k] === ":") similarities++;
      }
    }

    const alignedLen = aligned1.length;
    return {
      score: bestScore,
      algo: isLocal ? "Smith–Waterman (Lokal)" : "Needleman–Wunsch (Global)",
      aligned1,
      aligned2,
      midline,
      start1: i + 1,
      end1: bestI,
      start2: j + 1,
      end2: bestJ,
      alignedLen,
      matches,
      similarities,
      gaps,
      gapOpens,
      identityPct: alignedLen ? (matches / alignedLen) * 100 : 0,
      similarityPct: alignedLen ? (similarities / alignedLen) * 100 : 0,
      gapPct: alignedLen ? (gaps / alignedLen) * 100 : 0,
      path,
      heat,
      rows: n + 1,
      cols
    };
  }

  /**
   * Computes sliding-window Dot Plot forward dots and (for DNA) reverse-complement inversion dots
   */
  function computeDotPlot(seq1, seq2, windowSize, threshold, includeRevComp) {
    const n = seq1.length;
    const m = seq2.length;
    const w = Math.max(1, Math.min(windowSize, n, m));
    const t = Math.max(1, Math.min(threshold, w));
    const half = Math.floor(w / 2);

    const forwardDots = [];
    // Scan diagonals in O(n*m) using sliding running match sum!
    for (let d = -(m - w); d <= n - w; d++) {
      let iStart = Math.max(0, d);
      let jStart = iStart - d;
      const diagLen = Math.min(n - iStart, m - jStart);
      if (diagLen < w) continue;

      let sum = 0;
      for (let k = 0; k < w; k++) {
        if (seq1[iStart + k] === seq2[jStart + k]) sum++;
      }
      if (sum >= t) forwardDots.push([iStart + half, jStart + half]);

      for (let k = w; k < diagLen; k++) {
        if (seq1[iStart + k] === seq2[jStart + k]) sum++;
        if (seq1[iStart + k - w] === seq2[jStart + k - w]) sum--;
        if (sum >= t) forwardDots.push([iStart + k - w + 1 + half, jStart + k - w + 1 + half]);
      }
    }

    const revDots = [];
    if (includeRevComp) {
      const rc2 = reverseComplement(seq2);
      for (let d = -(m - w); d <= n - w; d++) {
        let iStart = Math.max(0, d);
        let jStart = iStart - d;
        const diagLen = Math.min(n - iStart, m - jStart);
        if (diagLen < w) continue;

        let sum = 0;
        for (let k = 0; k < w; k++) {
          if (seq1[iStart + k] === rc2[jStart + k]) sum++;
        }
        if (sum >= t) {
          const origJ = m - 1 - (jStart + half);
          revDots.push([iStart + half, origJ]);
        }

        for (let k = w; k < diagLen; k++) {
          if (seq1[iStart + k] === rc2[jStart + k]) sum++;
          if (seq1[iStart + k - w] === rc2[jStart + k - w]) sum--;
          if (sum >= t) {
            const origJ = m - 1 - (jStart + k - w + 1 + half);
            revDots.push([iStart + k - w + 1 + half, origJ]);
          }
        }
      }
    }

    return { forwardDots, revDots, w, t };
  }

  const PRESETS = {
    hbb_indel: {
      molType: "dna",
      algo: "nw",
      window: 7,
      threshold: 6,
      h1: "Homo_sapiens_HBB_Exon1_WT",
      s1: "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACCATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGG",
      h2: "Pan_troglodytes_HBB_Exon1_IndelVariant",
      s2: "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAGCAGACACCATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGAGGCCCTGGGCAGGTTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTCGAGTCCTTTGGG"
    },
    repeats: {
      molType: "dna",
      algo: "sw",
      window: 7,
      threshold: 7,
      h1: "Genomic_Repeat_Inversion_Locus_A",
      s1: "GCTAGCTAGGCTACGTACGTACGTTTAGCGATCGATCGAACGTACGTACGTCCGGATCCGGAATTCCGAATTCGGATCCGGTTACGTACGTACGTCCCTAGCGATCGATCGAA",
      h2: "Genomic_Repeat_Inversion_Locus_B",
      s2: "GCTAGCTAGGCTACGTACGTACGTTTAGCGATCGATCGAAATCGAACGTACGTACGTCCGGATCCGGAATTCCGGATCCGGTTACGTACGTACGTCCCTTCGATCGATCGCTA"
    },
    hba_protein: {
      molType: "protein",
      algo: "nw",
      window: 5,
      threshold: 4,
      h1: "sp|P69905|HBA_HUMAN_Hemoglobin_Alpha",
      s1: "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR",
      h2: "sp|P01942|HBA_MOUSE_Hemoglobin_Alpha",
      s2: "MVLSGEDKSNIKAAWGKIGGHGAEYGAEALERMFASFPTTKTYFPHFDVSHGSAQVKGHGKKVADALASAAGHLDDLPGALSALSDLHAHKLRVDPVNFKLLSHCLLVTLASHHPADFTPAVHASLDKFLASVSTVLTSKYR"
    }
  };

  return {
    PRESETS,
    parseFasta,
    alignSequences,
    computeDotPlot
  };
})();

if (typeof window !== "undefined") {
  window.AlignEngine = AlignEngine;
}
