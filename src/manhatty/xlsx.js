/* manhatty xlsx.js: a small offline .xlsx writer (no library, no internet). One workbook of sheets with typed, formatted cells, merged
   cells, frozen panes, column widths and an autofilter; the zip is stored (not compressed), which every spreadsheet program reads.
   const wb = XL.workbook(); const s = wb.style({b: 1, fill: 'DCE6F1', num: '0.00E+00'});
   wb.sheet('Loci', {cols: [12, 30], rows: [[{v: 'Gene', s}, {v: 1.2e-8, s}]], merges: ['A1:B1'], freeze: [2, 3], filter: 'A3:B9'});
   const blob = await wb.blob(progress => ...);   // progress(0..1) while the sheets are written and packed                              */
(function (root) {
  'use strict';
  const CRC = new Uint32Array(256);
  for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; CRC[n] = c >>> 0; }
  function crc32(b) { let c = 0xFFFFFFFF; for (let i = 0; i < b.length; i++) c = CRC[(c ^ b[i]) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; }
  const enc = new TextEncoder();
  const tick = () => new Promise(r => setTimeout(r, 0));
  // XML text: escape, and drop characters XML 1.0 does not allow
  const xe = s => String(s).replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F￾￿]/g, '')
    .replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  function colName(i) { let s = ''; i++; while (i > 0) { const m = (i - 1) % 26; s = String.fromCharCode(65 + m) + s; i = Math.floor((i - 1) / 26); } return s; }
  const ref = (r, c) => colName(c) + (r + 1);

  function zip(files) {   // files: [{name, data: Uint8Array}] -> Blob (stored entries, UTF-8 names)
    const parts = [], cd = []; let off = 0;
    const d = new Date(), dt = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1),
      dd = ((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate();
    for (const f of files) {
      const nm = enc.encode(f.name), data = f.data, c = crc32(data);
      const h = new DataView(new ArrayBuffer(30));
      h.setUint32(0, 0x04034b50, true); h.setUint16(4, 20, true); h.setUint16(6, 0x0800, true); h.setUint16(8, 0, true);
      h.setUint16(10, dt, true); h.setUint16(12, dd, true); h.setUint32(14, c, true); h.setUint32(18, data.length, true);
      h.setUint32(22, data.length, true); h.setUint16(26, nm.length, true); h.setUint16(28, 0, true);
      parts.push(new Uint8Array(h.buffer), nm, data);
      const e = new DataView(new ArrayBuffer(46));
      e.setUint32(0, 0x02014b50, true); e.setUint16(4, 20, true); e.setUint16(6, 20, true); e.setUint16(8, 0x0800, true); e.setUint16(10, 0, true);
      e.setUint16(12, dt, true); e.setUint16(14, dd, true); e.setUint32(16, c, true); e.setUint32(20, data.length, true); e.setUint32(24, data.length, true);
      e.setUint16(28, nm.length, true); e.setUint16(30, 0, true); e.setUint16(32, 0, true); e.setUint16(34, 0, true); e.setUint16(36, 0, true);
      e.setUint32(38, 0, true); e.setUint32(42, off, true);
      cd.push(new Uint8Array(e.buffer), nm);
      off += 30 + nm.length + data.length;
    }
    const size = cd.reduce((a, b) => a + b.length, 0), end = new DataView(new ArrayBuffer(22));
    end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true);
    end.setUint32(12, size, true); end.setUint32(16, off, true);
    return new Blob([...parts, ...cd, new Uint8Array(end.buffer)], { type: 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet' });
  }

  function workbook() {
    const fonts = ['<font><sz val="11"/><color theme="1"/><name val="Calibri"/><family val="2"/></font>'],
      fills = ['<fill><patternFill patternType="none"/></fill>', '<fill><patternFill patternType="gray125"/></fill>'],
      borders = ['<border><left/><right/><top/><bottom/><diagonal/></border>'], numFmts = [], xfs = ['<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'],
      seen = { '{}': 0 }, sheets = [];
    const idx = (a, x) => { let i = a.indexOf(x); if (i < 0) { a.push(x); i = a.length - 1; } return i; };
    const BUILTIN = { '0': 1, '0.00': 2, '#,##0': 3, '#,##0.00': 4, '0%': 9, '0.00%': 10, '0.00E+00': 11, '@': 49 };
    const side = (n, c) => c ? `<${n} style="${c.style || 'thin'}"><color rgb="FF${c.color || c}"/></${n}>` : `<${n}/>`;
    /* style {b, i, color, sz, font, fill, num, h, v, wrap, rot (text rotation, 90 = bottom to top), border: {l, r, t, b: 'RRGGBB' or {style, color}}} -> cell style index */
    function style(o) {
      o = o || {}; const k = JSON.stringify(o); if (k in seen) return seen[k];
      const f = idx(fonts, `<font>${o.b ? '<b/>' : ''}${o.i ? '<i/>' : ''}<sz val="${o.sz || 11}"/>${o.color ? `<color rgb="FF${o.color}"/>` : '<color theme="1"/>'}<name val="${xe(o.font || 'Calibri')}"/><family val="2"/></font>`);
      const fl = o.fill ? idx(fills, `<fill><patternFill patternType="solid"><fgColor rgb="FF${o.fill}"/><bgColor indexed="64"/></patternFill></fill>`) : 0;
      const bo = o.border || {}, bd = o.border ? idx(borders, `<border>${side('left', bo.l)}${side('right', bo.r)}${side('top', bo.t)}${side('bottom', bo.b)}<diagonal/></border>`) : 0;
      let nf = 0; if (o.num) nf = o.num in BUILTIN ? BUILTIN[o.num] : 164 + idx(numFmts, o.num);
      const al = (o.h || o.v || o.wrap || o.rot) ? `<alignment${o.h ? ` horizontal="${o.h}"` : ''}${o.v ? ` vertical="${o.v}"` : ''}${o.rot ? ` textRotation="${o.rot}"` : ''}${o.wrap ? ' wrapText="1"' : ''}/>` : '';
      xfs.push(`<xf numFmtId="${nf}" fontId="${f}" fillId="${fl}" borderId="${bd}" xfId="0"${nf ? ' applyNumberFormat="1"' : ''}${f ? ' applyFont="1"' : ''}` +
        `${fl ? ' applyFill="1"' : ''}${bd ? ' applyBorder="1"' : ''}${al ? ` applyAlignment="1">${al}</xf>` : '/>'}`);
      return (seen[k] = xfs.length - 1);
    }
    function stylesXml() {
      return '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">' +
        (numFmts.length ? `<numFmts count="${numFmts.length}">${numFmts.map((f, i) => `<numFmt numFmtId="${164 + i}" formatCode="${xe(f)}"/>`).join('')}</numFmts>` : '') +
        `<fonts count="${fonts.length}">${fonts.join('')}</fonts><fills count="${fills.length}">${fills.join('')}</fills>` +
        `<borders count="${borders.length}">${borders.join('')}</borders>` +
        '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>' +
        `<cellXfs count="${xfs.length}">${xfs.join('')}</cellXfs>` +
        '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>';
    }
    /* sheet(name, {cols: [width...], rows: [[cell...]], heights: {row index: points}, merges: ['A1:C1'], freeze: [cols, rows], filter: 'A3:Z9', tab: 'RRGGBB'})
       cell: null, a value, or {v, s}; numbers are written as numbers, everything else as text */
    function sheet(name, o) { sheets.push({ name: String(name).replace(/[\[\]:*?/\\]/g, ' ').slice(0, 31), o }); }
    async function sheetXml(sh, si, progress) {
      const o = sh.o, rows = o.rows || [], out = [];
      const ncol = Math.max(1, ...rows.map(r => r.length), (o.cols || []).length);
      out.push('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" ' +
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">');
      if (o.tab) out.push(`<sheetPr><tabColor rgb="FF${o.tab}"/></sheetPr>`);
      out.push(`<dimension ref="A1:${ref(Math.max(rows.length - 1, 0), ncol - 1)}"/>`);
      const [fc, fr] = o.freeze || [0, 0];
      out.push(`<sheetViews><sheetView workbookViewId="0"${si === 0 ? ' tabSelected="1"' : ''}${o.grid === false ? ' showGridLines="0"' : ''}>`);
      if (fc || fr) {
        const pane = fc && fr ? 'bottomRight' : fr ? 'bottomLeft' : 'topRight';
        out.push(`<pane${fc ? ` xSplit="${fc}"` : ''}${fr ? ` ySplit="${fr}"` : ''} topLeftCell="${ref(fr, fc)}" activePane="${pane}" state="frozen"/>` +
          `<selection pane="${pane}" activeCell="${ref(fr, fc)}" sqref="${ref(fr, fc)}"/>`);
      }
      out.push('</sheetView></sheetViews><sheetFormatPr defaultRowHeight="15"/>');
      if (o.cols && o.cols.length) out.push('<cols>' + o.cols.map((w, i) => `<col min="${i + 1}" max="${i + 1}" width="${w}" customWidth="1"/>`).join('') + '</cols>');
      out.push('<sheetData>');
      const H = o.heights || {};
      for (let r = 0; r < rows.length; r++) {
        const row = rows[r] || [];
        let x = `<row r="${r + 1}"${H[r] ? ` ht="${H[r]}" customHeight="1"` : ''}>`;
        for (let c = 0; c < row.length; c++) {
          let cell = row[c]; if (cell == null) continue;
          if (typeof cell !== 'object') cell = { v: cell };
          const s = cell.s ? ` s="${cell.s}"` : '', v = cell.v;
          if (v == null || v === '' || (typeof v === 'number' && !isFinite(v))) { if (cell.s) x += `<c r="${ref(r, c)}"${s}/>`; continue; }
          x += typeof v === 'boolean' ? `<c r="${ref(r, c)}"${s} t="b"><v>${v ? 1 : 0}</v></c>`
            : typeof v === 'number' ? `<c r="${ref(r, c)}"${s}><v>${v}</v></c>`
            : `<c r="${ref(r, c)}"${s} t="inlineStr"><is><t xml:space="preserve">${xe(v)}</t></is></c>`;
        }
        out.push(x + '</row>');
        if (progress && r % 25 === 24) { progress((r + 1) / rows.length); await tick(); }
      }
      out.push('</sheetData>');
      if (o.filter) out.push(`<autoFilter ref="${o.filter}"/>`);
      if (o.merges && o.merges.length) out.push(`<mergeCells count="${o.merges.length}">${o.merges.map(m => `<mergeCell ref="${m}"/>`).join('')}</mergeCells>`);
      out.push('<pageMargins left="0.5" right="0.5" top="0.6" bottom="0.6" header="0.3" footer="0.3"/>');
      if (o.landscape) out.push('<pageSetup orientation="landscape"/>');
      out.push('</worksheet>');
      if (progress) progress(1);
      return out.join('');
    }
    /* progress(fraction, label): sheets take 90 %, packing the rest */
    async function blob(progress) {
      const P = progress || (() => { }), files = [], total = sheets.reduce((a, s) => a + Math.max(1, (s.o.rows || []).length), 0);
      let done = 0;
      for (let i = 0; i < sheets.length; i++) {
        const n = Math.max(1, (sheets[i].o.rows || []).length), base = done;
        const x = await sheetXml(sheets[i], i, f => P(0.9 * (base + f * n) / total, `Writing sheet “${sheets[i].name}”`));
        files.push({ name: `xl/worksheets/sheet${i + 1}.xml`, data: enc.encode(x) });
        done += n;
      }
      P(0.92, 'Writing styles'); await tick();
      const defs = sheets.map((s, i) => s.o.filter ? `<definedName name="_xlnm._FilterDatabase" localSheetId="${i}" hidden="1">'${xe(s.name.replace(/'/g, "''"))}'!` +
        s.o.filter.replace(/([A-Z]+)(\d+)/g, '$$$1$$$2') + '</definedName>' : '').join('');
      const W = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n';
      files.unshift(
        { name: '[Content_Types].xml', data: enc.encode(W + '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">' +
          '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>' +
          '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>' +
          sheets.map((s, i) => `<Override PartName="/xl/worksheets/sheet${i + 1}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>`).join('') +
          '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>' +
          '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>' +
          '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/></Types>') },
        { name: '_rels/.rels', data: enc.encode(W + '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' +
          '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>' +
          '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" Target="docProps/core.xml"/>' +
          '<Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" Target="docProps/app.xml"/></Relationships>') },
        { name: 'docProps/core.xml', data: enc.encode(W + '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" ' +
          'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">' +
          `<dc:creator>manhatty</dc:creator><dcterms:created xsi:type="dcterms:W3CDTF">${new Date().toISOString().replace(/\.\d+Z$/, 'Z')}</dcterms:created></cp:coreProperties>`) },
        { name: 'docProps/app.xml', data: enc.encode(W + '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties"><Application>manhatty</Application></Properties>') },
        { name: 'xl/workbook.xml', data: enc.encode(W + '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" ' +
          'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><bookViews><workbookView activeTab="0"/></bookViews><sheets>' +
          sheets.map((s, i) => `<sheet name="${xe(s.name)}" sheetId="${i + 1}" r:id="rId${i + 1}"/>`).join('') + '</sheets>' +
          (defs ? `<definedNames>${defs}</definedNames>` : '') + '</workbook>') },
        { name: 'xl/_rels/workbook.xml.rels', data: enc.encode(W + '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' +
          sheets.map((s, i) => `<Relationship Id="rId${i + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet${i + 1}.xml"/>`).join('') +
          `<Relationship Id="rId${sheets.length + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>`) },
        { name: 'xl/styles.xml', data: enc.encode(stylesXml()) });
      P(0.95, 'Packing the workbook'); await tick();
      const b = zip(files);
      P(1, 'Done');
      return b;
    }
    return { style, sheet, blob, colName, ref };
  }
  const XL = { workbook, colName, crc32 };
  root.XL = XL;
  if (typeof module !== 'undefined' && module.exports) module.exports = XL;
})(typeof window !== 'undefined' ? window : globalThis);
