// BactoPainter - p5.js Genome Visualization

let genomes = [];
let originalGenomeOrder = [];
let cellSize = 8;
let cellsPerRow = null;
let genomesPerRow = null;
let lineSpacing = 40;
let layout = 'grid';
let multiLayout = 'side';
let hoveredGene = null;
let hoveredGenome = null;
let transparentBg = false;
let hueShift = 0;
let weightBySize = false;
let ringDepth = false;
let sortOrder = 'loaded';
let heightMultiplier = 1;
let manualCanvasWidth = 800;

// ============ Canvas Size ============

function getEffectiveLineSpacing() {
  // Scale line spacing with cell size to prevent overlapping
  // Base bar height is cellSize * 3, with weight up to 1.5x
  const maxBarHeight = cellSize * 3 * 1.5;
  return Math.max(lineSpacing, maxBarHeight + 10);
}

function calculateContentSize(canvasWidth) {
  const numGenomes = genomes.length || 1;
  if (numGenomes === 0) return { w: 400, h: 300 };

  const maxGenes = Math.max(...genomes.map(g => g.genes?.length || 0));
  const padding = numGenomes > 1 ? 15 : 20;

  if (layout === 'linear') {
    const effectiveSpacing = getEffectiveLineSpacing();
    if (multiLayout === 'stack') {
      return { w: canvasWidth, h: numGenomes * effectiveSpacing + 40 };
    }
    return { w: canvasWidth, h: cellSize * 3 * 1.5 + 60 };
  }

  if (layout === 'grid') {
    const cols = cellsPerRow || Math.floor(Math.sqrt(maxGenes));
    const rows = Math.ceil(maxGenes / cols);
    const singleHeight = rows * cellSize + padding * 2 + 10;

    if (multiLayout === 'stack') {
      return { w: canvasWidth, h: numGenomes * singleHeight };
    }
    const genomeCols = genomesPerRow || numGenomes;
    const genomeRows = Math.ceil(numGenomes / genomeCols);
    return { w: canvasWidth, h: genomeRows * singleHeight };
  }

  if (layout === 'spiral') {
    const singleSize = Math.min(400, canvasWidth / (multiLayout === 'side' ? Math.min(numGenomes, genomesPerRow || numGenomes) : 1));
    if (multiLayout === 'stack') {
      return { w: canvasWidth, h: numGenomes * singleSize };
    }
    const genomeCols = genomesPerRow || numGenomes;
    const genomeRows = Math.ceil(numGenomes / genomeCols);
    return { w: canvasWidth, h: genomeRows * singleSize };
  }

  if (layout === 'circular') {
    const singleSize = 300;
    if (multiLayout === 'stack') {
      return { w: canvasWidth, h: numGenomes * singleSize };
    }
    const genomeCols = genomesPerRow || numGenomes;
    const genomeRows = Math.ceil(numGenomes / genomeCols);
    return { w: canvasWidth, h: genomeRows * singleSize };
  }

  return { w: canvasWidth, h: 400 };
}

function calculateCanvasSize() {
  const content = calculateContentSize(manualCanvasWidth);

  return {
    w: manualCanvasWidth,
    h: Math.max(150, Math.min(content.h * heightMultiplier, 5000))
  };
}

function updateCanvasSize() {
  const size = calculateCanvasSize();
  resizeCanvas(size.w, size.h);
  redraw();
}

function windowResized() {
  updateCanvasSize();
}

// ============ TSV Parsing ============

function parseTSV(lines) {
  const result = {
    genome_name: null, genome_length: null, gene_count: null,
    oric_position: null, color_mode: null, genes: []
  };

  let columns = [];
  const intCols = ['start', 'end', 'strand', 'length', 'r', 'g', 'b'];
  const floatCols = ['gc', 'cai', 'karlin', 'tetra'];  // Support both old (tetra) and new (cai, karlin) formats

  for (const line of lines) {
    if (!line.trim()) continue;

    if (line.startsWith('#')) {
      const match = line.match(/^#(\w+)=(.*)$/);
      if (match) {
        const [, key, value] = match;
        if (key === 'genome_length' || key === 'gene_count' || key === 'oric_position') {
          result[key] = value ? parseInt(value, 10) : null;
        } else {
          result[key] = value || null;
        }
      }
      continue;
    }

    if (!columns.length) {
      columns = line.split('\t');
      continue;
    }

    const values = line.split('\t');
    if (values.length < columns.length) continue;

    const gene = {};
    columns.forEach((col, i) => {
      if (intCols.includes(col)) gene[col] = parseInt(values[i], 10);
      else if (floatCols.includes(col)) gene[col] = parseFloat(values[i]);
      else gene[col] = values[i];
    });

    gene.color = { r: gene.r, g: gene.g, b: gene.b };
    delete gene.r; delete gene.g; delete gene.b;
    result.genes.push(gene);
  }

  return result;
}

// ============ Color Functions ============

function rgbToHsl(r, g, b) {
  r /= 255; g /= 255; b /= 255;
  const maxC = Math.max(r, g, b), minC = Math.min(r, g, b);
  let h, s, l = (maxC + minC) / 2;

  if (maxC === minC) {
    h = s = 0;
  } else {
    const d = maxC - minC;
    s = l > 0.5 ? d / (2 - maxC - minC) : d / (maxC + minC);
    if (maxC === r) h = ((g - b) / d + (g < b ? 6 : 0)) / 6;
    else if (maxC === g) h = ((b - r) / d + 2) / 6;
    else h = ((r - g) / d + 4) / 6;
  }
  return { h: h * 360, s: s * 100, l: l * 100 };
}

function hslToRgb(h, s, l) {
  h /= 360; s /= 100; l /= 100;
  if (s === 0) return { r: Math.round(l * 255), g: Math.round(l * 255), b: Math.round(l * 255) };

  const hue2rgb = (p, q, t) => {
    if (t < 0) t += 1;
    if (t > 1) t -= 1;
    if (t < 1/6) return p + (q - p) * 6 * t;
    if (t < 1/2) return q;
    if (t < 2/3) return p + (q - p) * (2/3 - t) * 6;
    return p;
  };
  const q = l < 0.5 ? l * (1 + s) : l + s - l * s;
  const p = 2 * l - q;
  return {
    r: Math.round(hue2rgb(p, q, h + 1/3) * 255),
    g: Math.round(hue2rgb(p, q, h) * 255),
    b: Math.round(hue2rgb(p, q, h - 1/3) * 255)
  };
}

function getShiftedColor(gene) {
  if (hueShift === 0) return gene.color;
  const hsl = rgbToHsl(gene.color.r, gene.color.g, gene.color.b);
  hsl.h = (hsl.h + hueShift) % 360;
  return hslToRgb(hsl.h, hsl.s, hsl.l);
}

// ============ UI Helpers ============

function toggleClass(elementId, className, condition) {
  const el = document.getElementById(elementId);
  if (el) el.classList.toggle(className, !condition);
}

function updateControlVisibility() {
  toggleClass('cellsPerRowLabel', 'hidden', layout === 'grid');
  toggleClass('lineSpacingLabel', 'hidden', layout === 'linear' && multiLayout === 'stack');
  toggleClass('ringDepthLabel', 'hidden', layout === 'circular');
  toggleClass('genomesPerRowLabel', 'hidden',
    (layout === 'grid' || layout === 'circular') && multiLayout === 'side' && genomes.length > 1);
  toggleClass('sortGenomesLabel', 'hidden', genomes.length > 1);
}

function sortGenomes() {
  if (!originalGenomeOrder.length) return;

  const getGenomeName = g => (g.genome_name || g.filename || '').toLowerCase();
  const getGenomeSize = g => g.genome_length || 0;
  const getGeneCount = g => g.genes?.length || 0;

  switch (sortOrder) {
    case 'name':
      genomes = [...originalGenomeOrder].sort((a, b) => getGenomeName(a).localeCompare(getGenomeName(b)));
      break;
    case 'name-desc':
      genomes = [...originalGenomeOrder].sort((a, b) => getGenomeName(b).localeCompare(getGenomeName(a)));
      break;
    case 'size':
      genomes = [...originalGenomeOrder].sort((a, b) => getGenomeSize(a) - getGenomeSize(b));
      break;
    case 'size-desc':
      genomes = [...originalGenomeOrder].sort((a, b) => getGenomeSize(b) - getGenomeSize(a));
      break;
    case 'genes':
      genomes = [...originalGenomeOrder].sort((a, b) => getGeneCount(a) - getGeneCount(b));
      break;
    case 'genes-desc':
      genomes = [...originalGenomeOrder].sort((a, b) => getGeneCount(b) - getGeneCount(a));
      break;
    default:
      genomes = [...originalGenomeOrder];
  }
}

function wrapTextByWords(str, maxWidth) {
  const words = str.split(/\s+/);
  const lines = [];
  let currentLine = '';

  for (const word of words) {
    if (!currentLine) {
      currentLine = word;
    } else if (currentLine.length + 1 + word.length <= maxWidth) {
      currentLine += ' ' + word;
    } else {
      lines.push(currentLine);
      currentLine = word;
    }
  }
  if (currentLine) lines.push(currentLine);
  return lines;
}

// ============ Genome Bounds Calculation ============

function calculateGenomeBounds(numGenomes, w, h) {
  if (numGenomes === 1) return [{ x: 0, y: 0, w, h }];

  const bounds = [];
  if (multiLayout === 'side') {
    const useGrid = (layout === 'grid' || layout === 'circular') && genomesPerRow && genomesPerRow < numGenomes;
    if (useGrid) {
      const cols = genomesPerRow;
      const rows = Math.ceil(numGenomes / cols);
      const cellW = w / cols, cellH = h / rows;
      for (let i = 0; i < numGenomes; i++) {
        bounds.push({ x: (i % cols) * cellW, y: Math.floor(i / cols) * cellH, w: cellW, h: cellH });
      }
    } else {
      const cellW = w / numGenomes;
      for (let i = 0; i < numGenomes; i++) {
        bounds.push({ x: i * cellW, y: 0, w: cellW, h });
      }
    }
  } else {
    const cellH = layout === 'linear' ? getEffectiveLineSpacing() : h / numGenomes;
    const startY = (h - cellH * numGenomes) / 2;
    for (let i = 0; i < numGenomes; i++) {
      bounds.push({ x: 0, y: startY + i * cellH, w, h: cellH });
    }
  }
  return bounds;
}

// ============ Size Weights ============

function calculateSizeWeights(genes) {
  if (!weightBySize) return null;
  const lengths = genes.map(g => g.length);
  const minLen = Math.min(...lengths), maxLen = Math.max(...lengths);
  const range = maxLen - minLen || 1;
  // Scale from 0.5 (smallest) to 1.5 (largest)
  return genes.map(g => 0.5 + (g.length - minLen) / range);
}

// ============ Hover Detection ============

function isInRect(mx, my, x, y, w, h) {
  return mx >= x && mx < x + w && my >= y && my < y + h;
}

function isInCircle(mx, my, cx, cy, radius) {
  return dist(mx, my, cx, cy) < radius;
}

function isInArcSegment(mx, my, cx, cy, innerR, outerR, startAngle, endAngle) {
  const dx = mx - cx, dy = my - cy;
  const mouseDist = sqrt(dx * dx + dy * dy);
  if (mouseDist < innerR || mouseDist > outerR) return false;

  let mouseAngle = atan2(dy, dx);
  const normalize = a => ((a % TWO_PI) + TWO_PI) % TWO_PI;
  const normStart = normalize(startAngle), normEnd = normalize(endAngle), normMouse = normalize(mouseAngle);

  return normStart <= normEnd
    ? normMouse >= normStart && normMouse < normEnd
    : normMouse >= normStart || normMouse < normEnd;
}

// ============ Drawing Functions ============

function drawGenes(ctx, genes, bounds, genomeIndex, geneData) {
  const sizeWeights = calculateSizeWeights(genes);

  switch (layout) {
    case 'grid': drawGrid(ctx, genes, bounds, genomeIndex, sizeWeights); break;
    case 'linear': drawLinear(ctx, genes, bounds, genomeIndex, sizeWeights); break;
    case 'spiral': drawSpiral(ctx, genes, bounds, genomeIndex, sizeWeights); break;
    case 'circular': drawCircular(ctx, genes, bounds, genomeIndex, sizeWeights, geneData); break;
  }
}

function drawGrid(ctx, genes, bounds, genomeIndex, sizeWeights) {
  const padding = genomes.length > 1 ? 15 : 20;
  const topPadding = genomes.length > 1 ? 20 : padding;
  const cols = cellsPerRow || floor(sqrt(genes.length));
  const baseSize = min(cellSize, floor((bounds.w - 2 * padding) / cols));

  genes.forEach((gene, i) => {
    const col = i % cols, row = floor(i / cols);
    const x = padding + col * baseSize, y = topPadding + row * baseSize;
    const size = sizeWeights ? baseSize * sizeWeights[i] : baseSize;
    const offset = (baseSize - size) / 2;
    const c = getShiftedColor(gene);

    if (ctx) {
      ctx.fill(c.r, c.g, c.b); ctx.noStroke();
      ctx.rect(x + offset, y + offset, size, size);
    } else {
      fill(c.r, c.g, c.b); noStroke();
      rect(x + offset, y + offset, size, size);
      if (isInRect(mouseX, mouseY, bounds.x + x, bounds.y + y, baseSize, baseSize)) {
        hoveredGene = gene; hoveredGenome = genomeIndex;
      }
    }
  });
}

function drawLinear(ctx, genes, bounds, genomeIndex, sizeWeights) {
  const baseBarHeight = cellSize * 3;
  const leftPadding = 30, rightPadding = 15;
  const totalWidth = bounds.w - leftPadding - rightPadding;

  // Draw genome number
  if (ctx) {
    ctx.fill(180); ctx.noStroke(); ctx.textSize(11); ctx.textAlign(RIGHT, CENTER);
    ctx.text(`${genomeIndex + 1}.`, leftPadding - 8, bounds.h / 2);
  } else {
    fill(180); noStroke(); textSize(11); textAlign(RIGHT, CENTER);
    text(`${genomeIndex + 1}.`, leftPadding - 8, bounds.h / 2);
  }

  genes.forEach((gene, i) => {
    const x = leftPadding + (i * totalWidth) / genes.length;
    const nextX = leftPadding + ((i + 1) * totalWidth) / genes.length;
    const geneWidth = nextX - x;
    const barHeight = sizeWeights ? baseBarHeight * sizeWeights[i] : baseBarHeight;
    const yTop = bounds.h / 2 - barHeight / 2;
    const c = getShiftedColor(gene);

    if (ctx) {
      ctx.fill(c.r, c.g, c.b); ctx.noStroke();
      ctx.rect(x, yTop, max(1, geneWidth - 0.5), barHeight);
    } else {
      fill(c.r, c.g, c.b); noStroke();
      rect(x, yTop, max(1, geneWidth - 0.5), barHeight);
      if (isInRect(mouseX, mouseY, bounds.x + x, bounds.y + yTop, geneWidth, barHeight)) {
        hoveredGene = gene; hoveredGenome = genomeIndex;
      }
    }
  });
}

function drawSpiral(ctx, genes, bounds, genomeIndex, sizeWeights) {
  const centerX = bounds.w / 2, centerY = bounds.h / 2;
  const maxRadius = min(bounds.w, bounds.h) / 2 - 40;
  const angleStep = (TWO_PI * 8) / genes.length;

  genes.forEach((gene, i) => {
    const angle = i * angleStep - HALF_PI;
    const r = map(i, 0, genes.length, 20, maxRadius);
    const x = centerX + cos(angle) * r, y = centerY + sin(angle) * r;
    const size = sizeWeights ? cellSize * sizeWeights[i] : cellSize;
    const c = getShiftedColor(gene);

    if (ctx) {
      ctx.fill(c.r, c.g, c.b); ctx.noStroke();
      ctx.ellipse(x, y, size, size);
    } else {
      fill(c.r, c.g, c.b); noStroke();
      ellipse(x, y, size, size);
      if (isInCircle(mouseX, mouseY, bounds.x + x, bounds.y + y, size / 2)) {
        hoveredGene = gene; hoveredGenome = genomeIndex;
      }
    }
  });

  // OriC marker
  if (ctx) {
    ctx.fill(255, 255, 0); ctx.ellipse(centerX, centerY, 10, 10);
    ctx.textSize(10); ctx.textAlign(CENTER); ctx.text('OriC', centerX, centerY - 15);
  } else {
    fill(255, 255, 0); ellipse(centerX, centerY, 10, 10);
    textSize(10); textAlign(CENTER); text('OriC', centerX, centerY - 15);
  }
}

function drawCircular(ctx, genes, bounds, genomeIndex, sizeWeights, geneData) {
  const centerX = bounds.w / 2, centerY = bounds.h / 2;
  const outerRadius = min(bounds.w, bounds.h) / 2 - 20;
  const baseRingWidth = cellSize * 2;
  const angleStep = TWO_PI / genes.length;

  genes.forEach((gene, i) => {
    const startAngle = i * angleStep - HALF_PI;
    const endAngle = startAngle + angleStep;
    const ringWidth = sizeWeights ? baseRingWidth * sizeWeights[i] : baseRingWidth;
    const c = getShiftedColor(gene);

    if (ctx) {
      ctx.fill(c.r, c.g, c.b); ctx.noStroke();
    } else {
      fill(c.r, c.g, c.b); noStroke();
    }

    if (!ringDepth) {
      if (ctx) {
        ctx.arc(centerX, centerY, outerRadius * 2, outerRadius * 2, startAngle, endAngle, PIE);
      } else {
        arc(centerX, centerY, outerRadius * 2, outerRadius * 2, startAngle, endAngle, PIE);
        if (isInArcSegment(mouseX - bounds.x, mouseY - bounds.y, centerX, centerY, 0, outerRadius, startAngle, endAngle)) {
          hoveredGene = gene; hoveredGenome = genomeIndex;
        }
      }
    } else {
      const innerRadius = outerRadius - ringWidth;
      drawWedge(ctx, centerX, centerY, innerRadius, outerRadius, startAngle, endAngle);
      if (!ctx && isInArcSegment(mouseX - bounds.x, mouseY - bounds.y, centerX, centerY, innerRadius, outerRadius, startAngle, endAngle)) {
        hoveredGene = gene; hoveredGenome = genomeIndex;
      }
    }
  });

  if (ringDepth) drawCenterInfo(ctx, centerX, centerY, genes.length, geneData, genomeIndex);
}

function drawWedge(ctx, cx, cy, innerR, outerR, startAngle, endAngle) {
  const target = ctx || window;
  target.beginShape();
  for (let a = startAngle; a <= endAngle; a += 0.02) {
    target.vertex(cx + cos(a) * outerR, cy + sin(a) * outerR);
  }
  target.vertex(cx + cos(endAngle) * outerR, cy + sin(endAngle) * outerR);
  for (let a = endAngle; a >= startAngle; a -= 0.02) {
    target.vertex(cx + cos(a) * innerR, cy + sin(a) * innerR);
  }
  target.vertex(cx + cos(startAngle) * innerR, cy + sin(startAngle) * innerR);
  target.endShape(CLOSE);
}

function drawCenterInfo(ctx, centerX, centerY, geneCount, geneData, genomeIndex) {
  const lines = [];
  if (genomes.length > 1) lines.push({ text: `${genomeIndex + 1}.`, size: 12, color: 200 });
  if (geneData?.genome_name) {
    wrapTextByWords(geneData.genome_name, 30).forEach(line => {
      lines.push({ text: line, size: 10, color: 220 });
    });
  }
  lines.push({ text: `${geneCount} genes`, size: 9, color: 150 });
  if (geneData?.genome_length) {
    lines.push({ text: `${(geneData.genome_length / 1e6).toFixed(2)} Mb`, size: 9, color: 150 });
  }

  const lineHeight = 14;
  let y = centerY - (lines.length * lineHeight) / 2 + lineHeight / 2;

  const target = ctx || window;
  target.textAlign(CENTER, CENTER);
  lines.forEach(line => {
    target.fill(line.color);
    target.textSize(line.size);
    target.text(line.text, centerX, y);
    y += lineHeight;
  });
}

// ============ Main Drawing ============

function drawGenome(geneData, bounds, genomeIndex) {
  if (!geneData.genes?.length) return;

  push();
  translate(bounds.x, bounds.y);

  if (genomes.length > 1 && layout !== 'circular' && layout !== 'linear') {
    fill(200); noStroke(); textAlign(LEFT, TOP); textSize(10);
    text(`${genomeIndex + 1}.`, 5, 5);
  }

  drawGenes(null, geneData.genes, bounds, genomeIndex, geneData);
  pop();
}

function draw() {
  transparentBg ? clear() : background(10);

  if (!genomes?.length) {
    fill(100); textAlign(CENTER, CENTER); textSize(16);
    text('Upload one or more genes.tsv files to visualize', width / 2, height / 2);
    return;
  }

  const genomeBounds = calculateGenomeBounds(genomes.length, width, height);
  genomes.forEach((genome, idx) => drawGenome(genome, genomeBounds[idx], idx));
  updateInfo();
}

// ============ Info Panel ============

function updateInfo() {
  if (!genomes?.length) {
    document.getElementById('info').innerHTML = '';
    document.getElementById('colorModeInfo').textContent = '';
    document.getElementById('hoverInfo').style.display = 'none';
    return;
  }

  let info = '<b>Loaded genomes:</b><br>';
  genomes.forEach((g, i) => {
    const name = g.genome_name ? `<i>${g.genome_name}</i> (${g.filename || ''})` : (g.filename || `Genome ${i + 1}`);
    const size = g.genome_length ? `${(g.genome_length / 1e6).toFixed(2)} Mb` : '?';
    info += `${i + 1}. ${name}: ${g.genes?.length || 0} genes, ${size}<br>`;
  });

  const mode = genomes[0].color_mode || 'relative';
  const modeDescs = {
    relative: 'Normalized within genome',
    absolute: 'Fixed biological scales',
    enhanced: 'Histogram equalized',
    hsl: 'HSL perceptual'
  };

  document.getElementById('colorModeInfo').textContent =
    `Color mode: ${mode} - ${modeDescs[mode] || mode}${hueShift > 0 ? ` | Hue shift: ${hueShift}°` : ''}`;

  const colorInfo = mode === 'hsl'
    ? '<b>Color (HSL):</b> Hue=GC, Sat=Karlin, Light=CAI'
    : '<b>Color (RGB):</b> R=CAI (codon bias), G=GC, B=Karlin (HGT signal)';

  document.getElementById('info').innerHTML = info + '<br>' + colorInfo;

  const hoverEl = document.getElementById('hoverInfo');
  if (hoveredGene) {
    const c = getShiftedColor(hoveredGene);
    const genomeLabel = genomes.length > 1 && hoveredGenome !== null
      ? `<small style="color:#888">${genomes[hoveredGenome].filename || ''}</small><br>` : '';
    // Support both old (tetra) and new (cai, karlin) formats
    const metricsInfo = hoveredGene.cai !== undefined
      ? `CAI: ${hoveredGene.cai.toFixed(3)}<br>Karlin: ${hoveredGene.karlin.toFixed(3)}`
      : `Tetra: ${hoveredGene.tetra?.toFixed(3) || 'N/A'}`;
    hoverEl.innerHTML = `${genomeLabel}<b>${hoveredGene.name}</b><br>
      Position: ${hoveredGene.start.toLocaleString()} - ${hoveredGene.end.toLocaleString()} (${hoveredGene.strand === 1 ? '+' : '-'})<br>
      Length: ${hoveredGene.length.toLocaleString()} bp<br>
      GC: ${(hoveredGene.gc * 100).toFixed(1)}%<br>
      ${metricsInfo}<br>
      RGB: (${c.r}, ${c.g}, ${c.b})`;
    hoverEl.style.display = 'block';
  } else {
    hoverEl.style.display = 'none';
  }
}

// ============ High Quality Export ============

function drawLegend(ctx, genomes, y) {
  const padding = 20;
  const lineHeight = 16;
  const fontSize = 11;

  ctx.fill(150);
  ctx.noStroke();
  ctx.textSize(fontSize);
  ctx.textAlign(LEFT, TOP);

  let currentY = y + 10;

  genomes.forEach((genome, idx) => {
    const name = genome.genome_name || genome.filename || `Genome ${idx + 1}`;
    const geneCount = genome.genes?.length || 0;
    const size = genome.genome_length ? `${(genome.genome_length / 1e6).toFixed(2)} Mb` : '';
    const info = size ? `${geneCount} genes, ${size}` : `${geneCount} genes`;
    const text = `${idx + 1}. ${name} — ${info}`;

    ctx.text(text, padding, currentY);
    currentY += lineHeight;
  });
}

function saveHighQualityPNG() {
  if (!genomes?.length) { alert('No genomes loaded to export'); return; }

  const scale = parseInt(document.getElementById('exportScale').value, 10);
  const legendHeight = genomes.length > 1 ? genomes.length * 16 + 25 : 0;
  const pg = createGraphics(width * scale, (height + legendHeight) * scale);
  pg.scale(scale);
  pg.clear();

  const genomeBounds = calculateGenomeBounds(genomes.length, width, height);
  genomes.forEach((genome, idx) => {
    if (!genome.genes?.length) return;
    pg.push();
    pg.translate(genomeBounds[idx].x, genomeBounds[idx].y);
    if (genomes.length > 1 && layout !== 'circular' && layout !== 'linear') {
      pg.fill(200); pg.noStroke(); pg.textAlign(LEFT, TOP); pg.textSize(10);
      pg.text(`${idx + 1}.`, 5, 5);
    }
    drawGenes(pg, genome.genes, genomeBounds[idx], idx, genome);
    pg.pop();
  });

  if (genomes.length > 1) {
    drawLegend(pg, genomes, height);
  }

  pg.save(`bactopainter_${scale}x.png`);
  pg.remove();
}

// ============ Setup & Events ============

function preload() {
  if (window.location.protocol !== 'file:') {
    loadStrings('genes.tsv',
      lines => {
        const genome = { ...parseTSV(lines), filename: 'genes.tsv' };
        originalGenomeOrder = [genome];
        genomes = [genome];
      },
      () => { genomes = []; originalGenomeOrder = []; }
    );
  } else {
    genomes = [];
    originalGenomeOrder = [];
  }
}

function setup() {
  const size = calculateCanvasSize();
  createCanvas(size.w, size.h).parent('canvas-container');
  noLoop();

  select('#layout').changed(() => { layout = select('#layout').value(); updateControlVisibility(); updateCanvasSize(); });
  select('#canvasWidth').input(() => { manualCanvasWidth = parseInt(select('#canvasWidth').value(), 10); document.getElementById('canvasWidthValue').textContent = manualCanvasWidth + 'px'; updateCanvasSize(); });
  select('#cellSize').input(() => { cellSize = parseInt(select('#cellSize').value(), 10); updateCanvasSize(); });
  select('#heightMultiplier').input(() => { heightMultiplier = parseFloat(select('#heightMultiplier').value()); document.getElementById('heightMultiplierValue').textContent = heightMultiplier + 'x'; updateCanvasSize(); });
  select('#cellsPerRow').input(() => { cellsPerRow = select('#cellsPerRow').value() ? parseInt(select('#cellsPerRow').value(), 10) : null; updateCanvasSize(); });
  select('#genomesPerRow').input(() => { genomesPerRow = select('#genomesPerRow').value() ? parseInt(select('#genomesPerRow').value(), 10) : null; updateCanvasSize(); });
  select('#multiLayout').changed(() => { multiLayout = select('#multiLayout').value(); updateControlVisibility(); updateCanvasSize(); });
  select('#lineSpacing').input(() => { lineSpacing = parseInt(select('#lineSpacing').value(), 10); updateCanvasSize(); });
  select('#hueShift').input(() => { hueShift = parseInt(select('#hueShift').value(), 10); document.getElementById('hueShiftValue').textContent = hueShift + '°'; redraw(); });
  select('#weightBySize').changed(() => { weightBySize = select('#weightBySize').checked(); redraw(); });
  select('#ringDepth').changed(() => { ringDepth = select('#ringDepth').checked(); redraw(); });
  select('#sortGenomes').changed(() => { sortOrder = select('#sortGenomes').value(); sortGenomes(); redraw(); });
  select('#clearGenomes').mousePressed(() => { genomes = []; originalGenomeOrder = []; document.getElementById('fileInput').value = ''; document.getElementById('sortGenomes').value = 'loaded'; sortOrder = 'loaded'; updateControlVisibility(); updateCanvasSize(); });
  select('#save').mousePressed(() => { transparentBg = true; redraw(); saveCanvas('bactopainter', 'png'); transparentBg = false; redraw(); });
  select('#saveHQ').mousePressed(saveHighQualityPNG);

  document.getElementById('fileInput').addEventListener('change', e => {
    Array.from(e.target.files).forEach(file => {
      const reader = new FileReader();
      reader.onload = evt => {
        try {
          const genome = { ...parseTSV(evt.target.result.split('\n')), filename: file.name };
          originalGenomeOrder.push(genome);
          sortGenomes();
          updateControlVisibility();
          updateCanvasSize();
        } catch (err) {
          alert('Invalid TSV file: ' + err.message);
        }
      };
      reader.readAsText(file);
    });
  });

  updateControlVisibility();
}

function mouseMoved() {
  hoveredGene = null;
  hoveredGenome = null;
  redraw();
}
