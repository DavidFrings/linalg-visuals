/* Create a PDF with solved pictures and short notes, for revising a study session.
 *
 * Usage: node overview.js session.json out.pdf
 * Requires: npm install playwright
 * session.json: {"title": str, "subtitle": str, "sections": [{"title": str, "text": str, "pictures": [str, ...]}]}
 * A picture is one linalg-visuals command, for example: rechenweg "4 -1; 2 3" "5 13"
 */
const fs = require('fs');
const path = require('path');
const { chromium } = require('playwright');

const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

// Light colors for paper. The library takes all colors from these classes and variables.
const COLORS = { blue: ['#e6f1fb', '#0c447c'], teal: ['#e1f5ee', '#085041'], purple: ['#eeedfe', '#3c3489'], amber: ['#faeeda', '#633806'], coral: ['#faece7', '#712b13'], pink: ['#fbeaf0', '#72243e'], gray: ['#f1efe8', '#444441'] };
const CSS = `
:root{--text-primary:#1d1d1b;--text-secondary:#5f5e5a;--text-muted:#7b7a74;--border:#dddcd5;--text-accent:#1f5fbf;--text-success:#1c7a3b;--text-warning:#9a6700;--text-danger:#b3261e}
body{margin:0;color:var(--text-primary);font:15px/1.45 'Linalg Serif',serif}
h1{font-size:25px;margin:0}h2{font-size:19px;margin:0 0 4px}p{margin:0 0 8px;white-space:pre-line}.sub{color:var(--text-secondary)}
section{border-top:1.5px solid var(--text-muted);padding:12px 0 14px}h2,p{break-after:avoid}svg{break-inside:avoid;max-height:235mm}
.t,.th{fill:var(--text-primary)}.th{font-weight:500}.ts{fill:var(--text-secondary)}.arr{stroke:var(--text-secondary);stroke-width:1.5}
${Object.entries(COLORS).map(([k, [fill, text]]) => `.c-${k}>rect{fill:${fill}}.c-${k}>text{fill:${text}!important}`).join('')}`;

async function main() {
  const [source, target] = process.argv.slice(2);
  if (!source || !target) throw new Error('Usage: node overview.js session.json out.pdf');
  const data = JSON.parse(fs.readFileSync(source, 'utf8'));
  // show every step at once, with all results
  const picture = c => { const [first, ...rest] = c.split('\n'); return `<pre class="rb">${esc([`${first} --alles --fertig`, ...rest].join('\n'))}</pre>`; };
  const body = data.sections.map(s => `<section><h2>${esc(s.title)}</h2>${s.text ? `<p>${esc(s.text)}</p>` : ''}${(s.pictures || []).map(picture).join('')}</section>`).join('');
  const browser = await chromium.launch();
  try {
    const page = await browser.newPage({ viewport: { width: 680, height: 960 } });
    await page.setContent(`<!DOCTYPE html><meta charset="utf-8"><title>${esc(data.title)}</title><style>${CSS}</style><h1>${esc(data.title)}</h1><p class="sub">${esc(data.subtitle || '')}</p>${body}`);
    await page.addScriptTag({ path: path.join(__dirname, '..', 'linalg-visuals.js') });
    await page.waitForFunction(() => !document.querySelector('.rb'));
    const failed = await page.evaluate(() => [...document.querySelectorAll('section div')].map(e => e.textContent).filter(t => t.startsWith('Fehler: ')));
    if (failed.length) throw new Error(failed.join('\n'));
    // a heading must not stand alone at the end of a page
    await page.evaluate(() => {
      for (const s of document.querySelectorAll('section')) {
        const first = s.querySelector('svg[role]');
        if (first) first.parentElement.prepend(...s.querySelectorAll(':scope > h2, :scope > p'));
      }
      for (const e of document.querySelectorAll('svg[role]')) e.parentElement.style.breakInside = 'avoid';
    });
    await page.pdf({ path: target, format: 'A4', printBackground: true, displayHeaderFooter: true, headerTemplate: '<span></span>', footerTemplate: '<div style="width:100%;text-align:center;font-size:9px;color:#777"><span class="pageNumber"></span> / <span class="totalPages"></span></div>', margin: { top: '14mm', bottom: '16mm', left: '15mm', right: '15mm' } });
  } finally {
    await browser.close();
  }
}

main().catch(e => { console.error(e.message); process.exit(1); });
