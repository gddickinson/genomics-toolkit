// Faint DNA double helices drifting across the page: two phase-shifted strands with base-pair rungs coloured by
// base (A/T/G/C in the accent colours). Cheap (about 15 frames per second, paused in hidden tabs) and off under
// prefers-reduced-motion.
export function background(canvas) {
  if (!canvas || matchMedia('(prefers-reduced-motion: reduce)').matches) return;
  const g = canvas.getContext('2d');
  const fit = () => { canvas.width = innerWidth; canvas.height = innerHeight; };
  fit(); addEventListener('resize', fit);
  const css = getComputedStyle(document.documentElement);
  const cols = ['--accent', '--accent2', '--accent3', '--warn'].map(v => css.getPropertyValue(v).trim() || '#a6ff3e');
  // three helices at different heights, angles and speeds
  const helices = [{ y: 0.22, tilt: -0.08, amp: 26, speed: 0.00035, alpha: 0.22 },
    { y: 0.62, tilt: 0.05, amp: 34, speed: -0.00025, alpha: 0.16 },
    { y: 0.9, tilt: -0.03, amp: 20, speed: 0.0005, alpha: 0.12 }];
  const bases = Array.from({ length: 400 }, () => Math.floor(Math.random() * 4));
  let last = 0;
  const tick = t => {
    requestAnimationFrame(tick);
    if (document.hidden || t - last < 66) return;
    last = t;
    const W = canvas.width, H = canvas.height;
    g.clearRect(0, 0, W, H);
    for (const h of helices) {
      const step = 18, n = Math.ceil(W / step) + 2, ph = t * h.speed;
      for (let i = 0; i < n; i++) {
        const x = i * step, y0 = h.y * H + (x - W / 2) * h.tilt, a = i * 0.35 + ph;
        const s1 = Math.sin(a), s2 = Math.sin(a + Math.PI), depth = Math.cos(a);
        g.globalAlpha = h.alpha * (0.45 + 0.35 * Math.abs(depth));
        g.strokeStyle = cols[bases[i % bases.length]];
        g.lineWidth = 1.2;
        g.beginPath(); g.moveTo(x, y0 + h.amp * s1); g.lineTo(x, y0 + h.amp * s2); g.stroke();
        g.fillStyle = cols[0];
        g.beginPath(); g.arc(x, y0 + h.amp * s1, 2.1, 0, 6.283); g.fill();
        g.fillStyle = cols[2];
        g.beginPath(); g.arc(x, y0 + h.amp * s2, 2.1, 0, 6.283); g.fill();
      }
    }
    g.globalAlpha = 1;
  };
  requestAnimationFrame(tick);
}
