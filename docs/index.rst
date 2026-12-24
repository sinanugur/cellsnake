CellSnake 2.0
=============

Analyze cell-called RNA counts with Seurat v5 and Snakemake. CellSnake checks
each capture separately, then clusters the retained cells together. Each
analysis gives you an offline report, marker tables and a complete Seurat
object by default.

.. container:: routes

   * :doc:`Install CellSnake <v2/release>`
     Set up Linux, Docker or Slurm.
   * :doc:`Run the quickstart <v2/tutorial>`
     Check a 120-cell example offline.
   * :doc:`Explore four donors <v2/pbmc>`
     Follow 22,203 PBMC barcodes through QC and integration.

Start with your data
--------------------

With CellSnake installed, put one capture per row in a
:doc:`sample sheet <v2/inputs>`. Run quality control first and open
``study/results/qc/report.html`` before continuing.

.. code-block:: bash

   cellsnake run samples.csv -o study --until qc
   cellsnake run -o study --cores 4

Open ``study/results/index.html`` to explore the analysis. To try another
resolution, give it a name. The original result stays available for comparison.

.. code-block:: bash

   cellsnake run -o study --name fine --from default --resolution 1.2
   cellsnake config -o study --diff default fine

See :doc:`what changes on a rerun <v2/reruns>` or
:doc:`open the result in R <v2/results>`.

A real four-donor analysis
--------------------------

.. figure:: v2/figures/baseline-umap_samples.png
   :alt: Unintegrated PBMC UMAP colored by donor, showing both mixed and donor-enriched regions.
   :width: 560px

   Each point is one of 20,152 cells retained by QC in the RC1 benchmark.
   Follow the :doc:`PBMC example <v2/pbmc>` to see which clusters are dominated
   by one donor and how integration changes the result.

.. toctree::
   :caption: Getting started
   :maxdepth: 1
   :hidden:

   Installation <v2/release>
   Quickstart <v2/tutorial>
   v2/inputs

.. toctree::
   :caption: Analysis
   :maxdepth: 1
   :hidden:

   v2/workflow
   v2/integration
   v2/reruns
   v2/results

.. toctree::
   :caption: Worked examples
   :maxdepth: 1
   :hidden:

   v2/pbmc
   v2/benchmarks

.. toctree::
   :caption: Reference
   :maxdepth: 1
   :hidden:

   v2/cli
   v2/configuration
   v2/troubleshooting
   v2/migration
   v2/changelog

.. toctree::
   :caption: Development
   :maxdepth: 1
   :hidden:

   Design notes <v2/design>
   Implementation plan <v2/implementation>
