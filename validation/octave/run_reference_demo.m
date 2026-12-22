% SPDX-License-Identifier: GPL-3.0-or-later
% Reference run of LeafGen v1.0.0 with the settings of the published demo
% script src/main_qsm_direct.m, for the validation of leafgen-py.
% srcdir is the src folder of a LeafGen v1.0.0 checkout with
% leafgen-v1.0.0-octave-compat.patch applied (syntax changes for Octave only).
% Only the seeding and the saving of the result are added here; LeafGen's
% generate_foliage_qsm_direct is called as published.
%
% This file is part of leafgen-py; GPL-3.0-or-later.
%
% Usage (octave-cli): run_reference_demo(srcdir, seed, outfile)
function run_reference_demo(srcdir, seed, outfile, filename, area, factor)
  olddir = pwd();
  cd(srcdir);
  addpath(fullfile(srcdir, "qsm-direct-method"));
  addpath(fullfile(srcdir, "classes"));
  addpath(fullfile(srcdir, "common-functions"));

  rand("state", seed);
  randn("state", seed);

  if nargin == 3
    filename = "example-data/ExampleQSM.mat";
  end
  QSM = importdata(filename);

  % ---- settings copied verbatim from main_qsm_direct.m (v1.0.0) ----
  LeafProperties.vertices = [0.0    0.0    0.0;
                             -0.04  0.02   0.0;
                             0.0    0.10   0.0;
                             0.04   0.02   0.0];
  LeafProperties.triangles = [1 2 3;
                              1 3 4];
  LeafProperties.petioleLengthLimits = [0.08 0.10];
  TargetDistributions.dTypeLADDh = 'beta';
  TargetDistributions.pLADDh = [22 3];
  TargetDistributions.dTypeLADDd = 'weibull';
  TargetDistributions.pLADDd = [3.3 2.8];
  TargetDistributions.dTypeLADDc = 'vonmises';
  TargetDistributions.pLADDc = [5/4*pi 0.1];
  TargetDistributions.dTypeLODinc = 'dewit';
  TargetDistributions.fun_pLODinc = @(h,d,c) [1 2];
  TargetDistributions.dTypeLODaz = 'uniform';
  TargetDistributions.fun_pLODaz = @(h,d,c) [];
  TargetDistributions.dTypeLSD = 'normal';
  TargetDistributions.fun_pLSD = @(h,d,c) [0.004 0.00025^2];
  totalLeafArea = 50;
  % ------------------------------------------------------------------

  if nargin < 6
    factor = 2;
  end
  if nargin >= 5
    TargetDistributions.dTypeLODinc = 'spherical';
    TargetDistributions.fun_pLODinc = @(h,d,c) [];
    totalLeafArea = area;
  end
  t0 = tic();
  [Leaves, QSMbc] = generate_foliage_qsm_direct(QSM, TargetDistributions, ...
                                                LeafProperties, totalLeafArea, ...
                                                'OverSamplingFactor', factor);
  elapsed = toc(t0);

  [V, F] = Leaves.compute_geometry(false);
  out.leaf_start_point = Leaves.leaf_start_point;
  out.leaf_direction = Leaves.leaf_direction;
  out.leaf_normal = Leaves.leaf_normal;
  out.leaf_scale = Leaves.leaf_scale;
  out.leaf_parent = Leaves.leaf_parent;
  out.petiole_start_point = Leaves.petiole_start_point;
  out.leaf_area_total = Leaves.leaf_area;
  out.leaf_count = Leaves.leaf_count;
  out.base_area = Leaves.base_area;
  out.vertices = V;
  out.faces = F;
  out.seed = seed;
  out.oversampling_factor = factor;
  out.requested_area = totalLeafArea;
  out.elapsed_s = elapsed;
  out.octave_version = OCTAVE_VERSION;
  cd(olddir);
  save("-v7", outfile, "-struct", "out");
  printf("seed %d: %d leaves, area %.6f, %.1f s\n", seed, out.leaf_count, out.leaf_area_total, elapsed);
end
