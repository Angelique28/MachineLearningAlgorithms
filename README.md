<h1>Biomarker Signature Analysis in Multiple Myeloma Extracellular Vesicles</h1>
This analysis pipeline focuses on the identification of diagnostic and prognostic biomarker signatures for Multiple Myeloma (MM) using proteomic data derived from bone marrow (BM) and peripheral blood (PB) extracellular vesicles (EVs).
<h2>Data</h2>
<p>The analysis expects data in the <code>/data</code> folder. The proteomic datasets were stratified into clinically relevant groups to support biomarker classification tasks, including:</p>
<ul>
  <li><strong>Normal</strong> – Healthy controls</li>
  <li><strong>Asymptomatic MM</strong> – Monoclonal Gammopathy of Undetermined Significance (MGUS)</li>
  <li><strong>Initial Diagnosis </strong> – (ID)</li>
  <li><strong>Relapse </strong> – (REL)</li>
  <li><strong>Remission </strong> – (REM)</li>
  <li><strong>Active Symptomatic MM</strong> – Combined group of ID + REL (used only for MM BM EV dataset)</li>
</ul>

<h4>MM BM EV Classification Models:</h4>
<ul>
	<li><strong>General asymptomatic and symptomatic MM model</strong> - (Normal vs MGUS vs Active symptomatic MM + REM)</li>
	<li><strong>Active symptomatic MM model</strong> - (Normal + MGUS vs ID + REL)</li>
</ul>

<h4>MM PB EV Classification Models:</h4>
<ul>
	<li><strong>General asymptomatic and symptomatic MM model</strong> - (Normal vs MGUS vs ID + REL + REM)</li>
	<li><strong>Asymptomatic MM model</strong> - (Normal vs MGUS)</li>
	<li><strong>Initial diagnosis model</strong> - (Normal + MGUS vs ID)</li>
	<li><strong>Relapse model</strong> - (Normal + REM vs REL)</li>
</ul>

<h2>Analysis Pipeline</h2>
<p>The analysis consists of a series of functions stored in the <code>/R</code> folder that are designed to be run in order. Run <code>script.R</code> in the <code>src</code> folder</p>
<p>This pipeline allows the evaluation of classification performance using optimal combinations of selected protein features, identified through L1 regularization. Models are fitted using logistic regression via the <code>glm</code> function and decision tree algorithms via the <code>rpart</code> package in R.</p>

