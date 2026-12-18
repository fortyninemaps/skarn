// Render HTML with a MathML alternative. The static site needs no JavaScript.
const { readFileSync } = require("node:fs");
const katex = require("katex");

const equations = JSON.parse(readFileSync(0, "utf8"));
const rendered = equations.map(([tex, displayMode]) => {
  try {
    return katex.renderToString(tex, { displayMode, strict: "error" });
  } catch (error) {
    console.error(error.message, "\n", tex);
    process.exit(1);
  }
});
process.stdout.write(JSON.stringify(rendered));
