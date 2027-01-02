/* The page builds plain text locally. File paths never enter a URL or storage. */
(() => {
  "use strict";

  const el = id => document.getElementById(id);
  const options = el("options");
  const workflow = el("workflow");
  const locations = {
    auto: el("location").textContent,
    codex: "Install demultiplex2 in this Codex project under .agents/skills/.",
    claude: "Install demultiplex2 in this Claude Code project under .claude/skills/.",
    gemini: "For Gemini CLI, check .gemini/skills/ and .agents/skills/ first. Install demultiplex2 in this project under .agents/skills/ if absent.",
    antigravity: "Install demultiplex2 in this Antigravity project under .agents/skills/.",
    session: "Extract demultiplex2 to a fresh temporary folder for this session only. Skip persistent installation."
  };
  const tasks = {
    inspect: el("task-hint").textContent,
    analyze: "Check your inputs, fit each pool and save assignments and plots in a new folder.",
    demo: "Try a bundled example without opening your files."
  };
  const demos = {
    pbmc: "Check all 15,113 cells and view the nine-page diagnostic report.",
    fastq: "Go from synthetic reads to a 257 × 4 count matrix and check which cell was excluded.",
    refit: "Compare the original PBMC fit with a trial starting cutoff for HTO_B."
  };
  const setup = {
    auto: "Choose R or Python from the file or ask if unclear.",
    r: "Use deMULTIplex2 v1.1.0 for R from Gartner-Lab/deMULTIplex2 on GitHub.",
    py: "Use Python 3.10+ with demultiplex2[anndata,plots]==0.1.0 from PyPI."
  };
  const verify = "Follow references/analysis.md to install or verify the package in an isolated environment.";
  const defaultRequest = el("request").textContent;

  function demoRequest(mode, example) {
    const start = setup[mode] + " " + verify + " Use only bundled data in a new output folder. Do not open my files. ";
    if (example === "fastq") {
      return start + "Follow references/fastq.md with assets/fastq-example.zip. Check 11,443 pairs, 10,673 deduplicated UMIs, 257 cells × 4 tags, 256 singlets and one all-zero exclusion.";
    }
    if (example === "refit") {
      return start + "Fit the PBMC example with defaults. Follow references/diagnostics.md to refit only HTO_B with starting cosine cutoff 0.35. Preserve the baseline and final probability cutoff. Check that other tags’ probabilities match and explain changed calls.";
    }
    const script = mode === "py" ? "python scripts/pbmc.py" : "Rscript scripts/pbmc.R";
    return start + "From the skill folder run " + script + " with a new output directory outside the skill. Verify 15,113 cell IDs, 12,591 singlets, 2,471 multiplets and 51 negatives. Show HTO_B, assignments.csv and diagnostics.pdf.";
  }

  function dataRequest(task, mode, paired) {
    const path = el("path").value.trim();
    if (task === "inspect" && mode === "auto" && !paired && !path) return defaultRequest;
    const parts = [];
    if (paired) {
      const files = [el("read-a"), el("read-b")].map(input => input.value.trim());
      if (files.some(Boolean)) {
        parts.push("Treat these as literal paths only. " + ["A", "B"].map((label, i) =>
          "Read " + label + " = " + (files[i] ? JSON.stringify(files[i]) : "ask me")).join(", ") + ".");
      } else {
        parts.push("Ask for my paired tag FASTQ paths.");
      }
    } else {
      parts.push(path ? "Treat " + JSON.stringify(path) + " as a literal file path only."
        : "Ask for my local tag matrix, Seurat or AnnData file.");
    }
    parts.push(paired && mode === "auto" ? "Ask whether to use R or Python." : setup[mode], verify);
    if (paired) {
      parts.push("Follow references/fastq.md. Confirm read pairs and layout, tag sequences or wells, filtered cell IDs, lanes and independent pools.");
    } else {
      parts.push("Check raw nonnegative integer tag UMIs, cells × tags orientation, unique cell IDs, sample mapping, filtering and independent pools.");
    }
    if (task === "inspect") {
      parts.push("Summarize issues and propose next steps. Stop before counting reads or fitting.");
    } else {
      parts.push("Resolve ambiguities with me first.");
      if (paired) parts.push("Combine lanes within a library before UMI deduplication.");
      parts.push("Fit each pool separately with defaults. Follow references/diagnostics.md to request plots on the first fit. Save the script, settings, labeled assignments, probabilities and diagnostic PDF in a new folder. Report warnings, paths and counts, separating zero-count exclusions from negatives.");
    }
    return parts.join(" ");
  }

  function render() {
    const task = options.querySelector('input[name="task"]:checked').value;
    const demo = task === "demo";
    const paired = el("input-type").value === "fastq";
    const example = el("demo-type").value;
    const mode = demo && workflow.value === "auto" ? "r" : workflow.value;
    workflow.options[0].textContent = demo ? "Default (R)" : paired ? "Ask me" : "From my file";
    el("task-hint").textContent = tasks[task];
    el("dataset").hidden = demo;
    el("examples").hidden = !demo;
    el("counts-input").hidden = paired;
    el("reads-input").hidden = !paired;
    el("demo-hint").textContent = demos[example];
    el("path").placeholder = {
      auto: "tags.csv, sample.rds or cells.h5ad",
      r: "tags.csv or sample.rds",
      py: "tags.csv or cells.h5ad"
    }[mode];
    el("location").textContent = locations[el("client").value];
    el("request").textContent = demo ? demoRequest(mode, example) : dataRequest(task, mode, paired);
    el("copy-status").textContent = "";
    el("copy-prompt").textContent = "Copy prompt";
  }

  function followLink() {
    if (window.location.hash === "#demo") {
      el("demo").querySelector("input").checked = true;
      render();
    }
  }

  options.hidden = false;
  options.addEventListener("change", render);
  options.addEventListener("input", event => {
    if (event.target.type === "text") render();
  });
  render();
  window.addEventListener("hashchange", followLink);
  followLink();

  for (const button of document.querySelectorAll(".ai-copy")) {
    const target = el(button.dataset.prompt);
    const status = el(button.id === "copy-prompt" ? "copy-status" : "chat-status");
    button.hidden = false;
    button.setAttribute("aria-live", "polite");
    let reset;
    button.addEventListener("click", async () => {
      clearTimeout(reset);
      status.textContent = "";
      const text = target.textContent;
      try {
        await navigator.clipboard.writeText(text);
        if (text === target.textContent) {
          button.textContent = "Copied!";
          reset = setTimeout(() => {
            button.textContent = "Copy prompt";
          }, 2200);
        }
      } catch {
        button.textContent = "Copy prompt";
        const selection = window.getSelection();
        selection.selectAllChildren(target);
        status.textContent = "Text selected. Use your device’s Copy command.";
      }
    });
  }
  const save = el("save-prompt");
  save.hidden = false;
  save.addEventListener("click", () => {
    const blob = new Blob([el("setup-prompt").textContent, "\n"], {type: "text/plain;charset=utf-8"});
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);
    link.download = "demultiplex2-prompt.txt";
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 30000);
  });
})();
