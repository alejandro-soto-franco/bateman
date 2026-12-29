//! Manufactured zero-dynamics event traces; no physical or clinical calibration.
use bateman_core::prelude::*;
use bateman_pd::{Auc, ExposureIntegrator};

fn main() {
    let g = CompartmentGraph::builder()
        .species("tracer")
        .compartment("a", VolumeML(1.0), &["tracer"])
        .dose_site("a")
        .build()
        .unwrap();
    let site = g.compartment_id("a").unwrap();
    let species = g.species_id("tracer").unwrap();
    let mut count = 0;
    for a in 1..=16 {
        for b in (a + 1)..=24 {
            let s = Schedule {
                doses: [(0, 1), (a, 2), (b, 3), (32, 4)]
                    .into_iter()
                    .map(|(tick, n)| {
                        Dose::single(
                            DoseSpec::NmolAbsolute(n as f64),
                            BodyWeightG(1.),
                            site,
                            TimeHr(tick as f64 / 64.),
                            species,
                        )
                    })
                    .collect(),
                t_end: TimeHr(32. / 64.),
            };
            let tr = Solver {
                dt_out: 3. / 64.,
                ..Solver::default()
            }
            .run(&g, &s, &ModelParameters::new())
            .unwrap();
            let amounts: Vec<_> = tr.y.iter().map(|r| r[0]).collect();
            let area = Auc.apply(&tr.t, &amounts);
            println!(
                "case,{a},{b},{:016x},{:016x}",
                area.to_bits(),
                tr.diagnostics.final_total.0.to_bits()
            );
            for (time, amount) in tr.t.iter().zip(amounts) {
                println!(
                    "row,{a},{b},{:016x},{:016x}",
                    time.0.to_bits(),
                    amount.to_bits()
                );
            }
            count += 1;
        }
    }
    eprintln!("{count} synthetic event trajectories");
}
