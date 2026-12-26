# Reproduction of the 22 December 2026 records

Python 3.13, unchanged programs, run from a copy of the archive.

## Exit codes

```
01_upstream_verify exit 0 2s
04_matter_gate exit 0 1s
05_cosmology_gate exit 0 2s
06_hierarchy_gate exit 0 1s
awut_atomic_qed_gate exit 0 1s
boundary_history_gate exit 0 3s
em_zipper_tests exit 0 1s
recurrence_gate exit 0 4s
sg_h_finite_resolution_gate exit 0 0s
directional_gate exit 0 1s
replay_new_tests exit 0 8s
awut2027_proof_checks exit 0 1s
awut2027_finite_resolution exit 0 4s
awut2027_memory_scale exit 0 32s
awut2027_effective_shell exit 0 0s
awut2027_c3_geometry exit 0 6s
awut2027_gravity_shell exit 0 1s
sgh_update exit 0 46s
```

## Comparison with the archived records

Records not listed are byte-identical. "Numbers only" means that the text is identical after digits are masked; the triple is the largest relative difference among values above 1e-9 and the two values.

```
01_upstream_verify.log numbers only; worst rel diff above 1e-9 abs: (4.765626853484679e-11, 0.7765483593813871, 0.7765483594183945)
04_matter_gate.log numbers only; worst rel diff above 1e-9 abs: (0.9545308433404934, 8.373917436064984e+65, 3.807549637542123e+64)
05_cosmology_gate.log numbers only; worst rel diff above 1e-9 abs: (0,)
06_hierarchy_gate.log numbers only; worst rel diff above 1e-9 abs: (9.337660792310613e-07, 4.399201558591415e-09, 4.3991974507662235e-09)
awut2027_finite_resolution.log numbers only; worst rel diff above 1e-9 abs: (0,)
awut2027_memory_scale.log numbers only; worst rel diff above 1e-9 abs: (0.005208333333333423, 1.92e-09, 1.91e-09)
awut2027_proof_checks.json numbers only; worst rel diff above 1e-9 abs: (1.5703812696317045e-11, 6.280046068673706, 6.280046068772327)
awut2027_proof_checks.log numbers only; worst rel diff above 1e-9 abs: (5.774888588459818e-13, 0.6926771826764, 0.692677182676)
awut_atomic_qed_gate.log numbers only; worst rel diff above 1e-9 abs: (0,)
boundary_history_gate.log numbers only; worst rel diff above 1e-9 abs: (0.5715837672831747, 4.7717e-10, 1.1138e-09)
directional_gate.log numbers only; worst rel diff above 1e-9 abs: (0,)
em_zipper_tests.log numbers only; worst rel diff above 1e-9 abs: (1.9687984820022273e-13, 0.003766735360470986, 0.0037667353604717278)
recurrence_gate.log numbers only; worst rel diff above 1e-9 abs: (1.687940645275467e-09, 1.4338692539084261, 1.43386925148814)
replay_new_tests.log numbers only; worst rel diff above 1e-9 abs: (0.9545308433404934, 8.373917436064984e+65, 3.807549637542123e+64)
sg_h_finite_resolution_gate.log numbers only; worst rel diff above 1e-9 abs: (9.11491740018162e-08, 0.180286861298, 0.180286877731)
sgh_update.log numbers only; worst rel diff above 1e-9 abs: (0.166521441256876, 0.000125306, 0.000150341)
sgh_update/microscopic_sgh_gate.log numbers only; worst rel diff above 1e-9 abs: (1.798829499268127e-15, -0.0925787873511798, -0.09257878735117997)
sgh_update/native_turning__derive_test.log numbers only; worst rel diff above 1e-9 abs: (7.691897457776611e-07, 6.928161155883572e-09, 6.928155826813054e-09)
sgh_update/paddle_transport__paddle.log numbers only; worst rel diff above 1e-9 abs: (6.10316567467306e-11, 2.9668248049517437e-05, 2.966824805132814e-05)
sgh_update/sgh_metric_gate__metric.log numbers only; worst rel diff above 1e-9 abs: (0.00011421895211262662, 2.0056272545532217e-08, 2.005398173909878e-08)
sgh_update/sgh_metric_gate__observable.log numbers only; worst rel diff above 1e-9 abs: (9.09881560460337e-11, 0.0008331796046725011, 0.0008331796045966916)
sgh_update/sgh_unified__clock_gate.log numbers only; worst rel diff above 1e-9 abs: (4.208762016368062e-15, 0.006594712532494412, 0.0065947125324943845)
sgh_update/sgh_unified__extended.log numbers only; worst rel diff above 1e-9 abs: (3.2955916685652087e-07, 1.0647708995887855e-09, 1.064770548683775e-09)
sgh_update/sgh_unified__history.log numbers only; worst rel diff above 1e-9 abs: (1.7433391416814364e-10, 1.5920927229351456e-07, 1.5920927232127013e-07)
sgh_update/sgh_unified__live.log numbers only; worst rel diff above 1e-9 abs: (6.748291754296047e-08, 3.94845862672355e-08, 3.948458893177076e-08)
sgh_update/sgh_unified__renorm.log numbers only; worst rel diff above 1e-9 abs: (1.3521506059374212e-10, 1.1867163376738828e-07, 1.1867163378343447e-07)
sgh_update/sgh_unified__scale.log numbers only; worst rel diff above 1e-9 abs: (0.1665167801848242, 0.00012530649370035007, 0.00015034075158482096)
identical 15 of 42
```

The two large differences are the norm of a diverging, rejected root (`04_matter_gate`, repeated in `replay_new_tests`) and a quadrature diagnostic (`sgh_unified__scale`). No reported physical quantity changes.
