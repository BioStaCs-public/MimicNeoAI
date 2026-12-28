// Pygments leaves shell commands and options as plain text between tokens.
for (const code of document.querySelectorAll(".language-bash pre > code")) {
  let continued = false;
  for (const line of code.children) {
    let command = !continued;
    for (const node of [...line.childNodes]) {
      const word = node.textContent.trim();
      if (!word) continue;
      if (node.nodeType === Node.TEXT_NODE) {
        const option = /^--?[\w-]+$/.test(word);
        if (option || command) {
          const span = document.createElement("span");
          span.className = option ? "k" : "nf";
          node.replaceWith(span);
          span.append(node);
        }
      }
      command = word === "mimicneoai";
    }
    continued = line.textContent.trimEnd().endsWith("\\");
  }
}

// Distinguish unquoted YAML numbers and booleans from paths and strings.
for (const value of document.querySelectorAll(".language-yaml .l-Scalar-Plain")) {
  if (/^(true|false|null)$/i.test(value.textContent)) value.classList.add("k");
  if (/^-?\d+(\.\d+)?$/.test(value.textContent)) value.classList.add("mi");
}
