// Draws each ```dot fence as SVG with Graphviz compiled to WebAssembly (@hpcc-js/wasm-graphviz, from jsDelivr)
let graphviz;

async function drawGraphviz() {
  const blocks = document.querySelectorAll("pre.graphviz");
  if (!blocks.length) return;
  if (!graphviz) {
    const { Graphviz } = await import("https://cdn.jsdelivr.net/npm/@hpcc-js/wasm-graphviz@1.32.1/dist/index.js");
    graphviz = await Graphviz.load();
  }
  for (const pre of blocks) {
    const drawing = document.createElement("div");
    drawing.className = "graphviz-drawing";
    drawing.style.cssText = "background: white; border-radius: 6px; padding: 1em; text-align: center; overflow-x: auto;";
    drawing.innerHTML = graphviz.dot(pre.textContent);
    pre.replaceWith(drawing);
  }
}

// Draw again after each instant-navigation page load
if (typeof document$ !== "undefined") {
  document$.subscribe(drawGraphviz);
} else {
  document.addEventListener("DOMContentLoaded", drawGraphviz);
}
