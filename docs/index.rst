cellsnake 2.1
=============

Analyze cell-called RNA counts with Seurat v5 and Snakemake. cellsnake checks
each capture separately, then clusters the retained cells together. Each
analysis gives you an offline report, marker tables and a complete Seurat
object by default.

.. container:: routes

   * :doc:`Install cellsnake <v2/release>`
     Set up Linux, Docker or Slurm.
   * :doc:`Run your first analysis <v2/tutorial>`
     Use your own samples or a small offline example.
   * :doc:`Explore four donors <v2/pbmc>`
     Follow 22,203 PBMC barcodes through QC and integration.

Start with your data
--------------------

Put one filtered Cell Ranger output per capture in ``data/``, or replace
``data/`` with a :doc:`sample sheet <v2/inputs>`. cellsnake creates the
project and saves your settings on the first run.

.. code-block:: bash

   cellsnake run data/ -o study

Open ``study/results/index.html`` to review QC, clusters and markers.
To try another resolution, give it a name. The original result stays
available for comparison.

.. code-block:: bash

   cellsnake run -o study --name fine --resolution 1.2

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

Citation
--------

If you use cellsnake in your research, please cite the paper and report
the software version you used. Run ``cellsnake --version`` to check it.

Umu SU, Rapp Vander-Elst K, Karlsen VT, Chouliara M, Bækkevold ES,
Jahnsen FL, Domanska D (2023).
`Cellsnake: a user-friendly tool for single-cell RNA sequencing analysis <https://doi.org/10.1093/gigascience/giad091>`_.
*GigaScience*, 12, giad091.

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
   v2/annotation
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
