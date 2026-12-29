//! Synthetic numerical event contracts only, not calibrated pharmacology.
use bateman_core::prelude::*;

fn fixture(rate: f64) -> (CompartmentGraph, CompartmentId, SpeciesId) {
    let g = CompartmentGraph::builder()
        .species("tracer")
        .compartment("a", VolumeML(1.0), &["tracer"])
        .compartment("sink", VolumeML(1.0), &["tracer"])
        .elimination("a", "tracer", RateHrInv(rate), "sink")
        .dose_site("a")
        .build()
        .unwrap();
    let site = g.compartment_id("a").unwrap();
    let species = g.species_id("tracer").unwrap();
    (g, site, species)
}

fn schedule(site: CompartmentId, species: SpeciesId, times: &[f64], end: f64) -> Schedule {
    Schedule {
        doses: times
            .iter()
            .map(|&t| {
                Dose::single(
                    DoseSpec::NmolAbsolute(1.0),
                    BodyWeightG(1.0),
                    site,
                    TimeHr(t),
                    species,
                )
            })
            .collect(),
        t_end: TimeHr(end),
    }
}

#[test]
fn exact_pre_and_post_boundary_values_and_printed_final_mass() {
    let (g, site, species) = fixture(0.0);
    let s = schedule(site, species, &[0., 0.5, 1.], 1.);
    let idx = g.index_of(site, species).unwrap();
    let tr = Solver {
        dt_out: 0.25,
        ..Solver::default()
    }
    .run(&g, &s, &ModelParameters::new())
    .unwrap();
    for (t, expected) in [(0.5, [1., 2.]), (1., [2., 3.])] {
        let actual: Vec<_> =
            tr.t.iter()
                .zip(&tr.y)
                .filter(|(a, _)| a.0 == t)
                .map(|(_, v)| v[idx])
                .collect();
        assert_eq!(actual, expected, "two traces at t={t}");
    }
    assert_eq!(tr.t.last().unwrap().0, 1.);
    assert_eq!(
        tr.y.last().unwrap().iter().sum::<f64>(),
        tr.diagnostics.final_total.0
    );
}

#[test]
fn off_grid_horizon_and_restart_are_exact_times() {
    let (g, site, species) = fixture(0.7);
    let s = schedule(site, species, &[0., 0.37], 0.91);
    let idx = g.index_of(site, species).unwrap();
    let tr = Solver {
        dt_out: 0.25,
        ..Solver::default()
    }
    .run(&g, &s, &ModelParameters::new())
    .unwrap();
    assert_eq!(tr.t.last().unwrap().0, 0.91);
    let expected = (-0.7f64 * 0.91).exp() + (-0.7f64 * (0.91 - 0.37)).exp();
    assert!((tr.y.last().unwrap()[idx] - expected).abs() < 1e-7);
    let boundary: Vec<_> =
        tr.t.iter()
            .zip(&tr.y)
            .filter(|(t, _)| t.0 == 0.37)
            .map(|(_, x)| x[idx])
            .collect();
    assert_eq!(boundary.len(), 2);
    assert!((boundary[0] - (-0.7f64 * 0.37).exp()).abs() < 1e-7);
    assert!((boundary[1] - boundary[0] - 1.).abs() < 1e-12);
}

#[test]
fn invalid_nonfinite_horizon_is_rejected_before_integrator() {
    let (g, site, species) = fixture(0.0);
    let s = schedule(site, species, &[0.], f64::NAN);
    assert!(
        Solver::default()
            .run(&g, &s, &ModelParameters::new())
            .is_err()
    );
}

#[test]
fn exact_distinct_event_times_are_not_fuzzily_merged() {
    let (g, site, species) = fixture(0.);
    let t1 = 0.25;
    let t2 = t1 + 0.75e-12;
    let t3 = t1 + 1.5e-12;
    let s = schedule(site, species, &[t1, t2, t3], 0.5);
    let tr = Solver::default()
        .run(&g, &s, &ModelParameters::new())
        .unwrap();
    let idx = g.index_of(site, species).unwrap();
    for (t, y) in [(t1, 1.), (t2, 2.), (t3, 3.)] {
        let vals: Vec<_> =
            tr.t.iter()
                .zip(&tr.y)
                .filter(|(a, _)| a.0 == t)
                .map(|(_, a)| a[idx])
                .collect();
        assert_eq!(vals, vec![y - 1., y]);
    }
    assert_eq!(tr.diagnostics.final_total.0, 3.);
}

#[test]
fn invalid_settings_and_amounts_are_rejected() {
    let (g, site, species) = fixture(0.);
    let s = schedule(site, species, &[0.], 1.);
    assert!(
        Solver {
            dt_out: 0.,
            ..Solver::default()
        }
        .run(&g, &s, &ModelParameters::new())
        .is_err()
    );
    let mut bad = s.clone();
    bad.doses[0].amount = DoseSpec::NmolAbsolute(f64::NAN);
    assert!(
        Solver::default()
            .run(&g, &bad, &ModelParameters::new())
            .is_err()
    );
    bad.doses[0].amount = DoseSpec::NmolAbsolute(-1.);
    assert!(
        Solver::default()
            .run(&g, &bad, &ModelParameters::new())
            .is_err()
    );
}
