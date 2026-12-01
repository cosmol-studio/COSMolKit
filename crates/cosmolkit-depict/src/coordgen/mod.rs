//! CoordGen 3.0.2 source port, BSD-3-Clause; see LICENSE.

mod alignment;
mod atom;
mod bond;
mod cip;
mod fragment;
mod fragment_builder;
mod fragmenter;
mod graph;
mod initialization;
mod interactions;
mod macrocycle;
mod maths;
mod minimizer;
mod orientation;
mod parent_direction;
mod placement;
mod polyomino;
mod stereo_output;
mod template_data;
mod templates;

pub(crate) mod adapter;
mod engine;
mod macrocycle_search;
mod ring_build;
mod vertex_scoring;
