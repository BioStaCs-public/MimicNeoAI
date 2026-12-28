---
title: User guide
hide:
  - navigation
  - toc
  - footer
---

<div class="mn-home">
<section class="mn-overview">
  <h1>MimicNeoAI</h1>
  <nav class="mn-shortcuts" aria-label="Getting started">
    <a href="installation/">Download and install</a>
    <a href="quick-start/">Quick start</a>
  </nav>
  <p>MimicNeoAI identifies and prioritises candidate epitopes from tumour sequencing data and compares them across antigen sources.</p>
  <table class="mn-inputs" aria-label="Discovery workflows">
    <thead><tr><th>Workflow</th><th>Required data</th><th>Guide</th></tr></thead>
    <tbody>
      <tr>
        <th scope="row"><a href="microbial/">Microbial</a></th>
        <td>Tumour RNA-seq or whole-genome sequencing. A matched normal is optional.</td>
        <td><a href="microbial/#quick-start">Example</a> <a href="microbial/#outputs">Outputs</a></td>
      </tr>
      <tr>
        <th scope="row"><a href="cryptic/">Cryptic</a></th>
        <td>RNA-seq from the tumour and a matched normal sample.</td>
        <td><a href="cryptic/#quick-start">Example</a> <a href="cryptic/#outputs">Outputs</a></td>
      </tr>
      <tr>
        <th scope="row"><a href="mutation-derived/">Mutation-derived</a></th>
        <td>Whole-exome sequencing of matched tumour and normal samples, plus a capture BED file.</td>
        <td><a href="mutation-derived/#quick-start">Example</a> <a href="mutation-derived/#outputs">Outputs</a></td>
      </tr>
    </tbody>
  </table>
</section>
<nav class="mn-directory" aria-label="Documentation directory">
  <section>
    <h2>Download</h2>
    <a class="mn-download" href="__REPO__/archive/refs/heads/main.zip">Source code (.zip)</a>
    <a href="installation/">Installation</a>
    <a href="database-and-paths/">Tools and databases</a>
    <a href="resources/">Study software and models</a>
  </section>
  <section>
    <h2>Workflows</h2>
    <a href="quick-start/">Quick start</a>
    <a href="binding/">HLA binding</a>
    <a href="immunogenicity/">Immunogenicity prediction</a>
    <a href="tiering/">Epitope prioritisation</a>
    <a href="mimicry/">Molecular mimicry</a>
  </section>
  <section>
    <h2>Documentation</h2>
    <a href="commands/">Command reference</a>
    <a href="cli/">Samples and configuration</a>
    <a href="cli/#multiple-samples">Sample sheets</a>
    <a href="quick-start/#reuse-existing-hla-typing">Reuse HLA typing results</a>
    <a href="rsem/">RNA quantification</a>
  </section>
  <section>
    <h2>Support</h2>
    <a href="troubleshooting/">Troubleshooting</a>
    <a href="database-and-paths/#preflight-checklist">Setup checklist</a>
    <a href="resources/#citing-mimicneoai">How to cite</a>
    <a href="resources/#licence">Licence</a>
  </section>
</nav>
<p class="mn-version">This guide covers the <a href="__REPO__">development version</a>. For the version used in the paper, see <a href="https://doi.org/10.5281/zenodo.25601656">MimicNeoAI v0.1.0 on Zenodo</a>.</p>
</div>
