#!/usr/bin/env python3
"""SYNTHETIC FIXTURES ONLY: reporting, validation, pairing and checkpoint contracts.

These tests do not run coatjava, read a real HIPO, or establish a physics result.
Run from the pack with: python -B -m unittest discover -s tests -v
NumPy is required by the calibration validation code being exercised.
"""
from __future__ import annotations

import contextlib
import copy
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import warnings
from unittest import mock

PACK = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PACK))
sys.path.insert(0, str(PACK / 'analysis'))
import calibration
import compute
import driver


FIT_CONFIG = dict(time_min_ns=0, time_max_ns=340, bin_width_ns=10,
                  monotonic_check_step_ns=1.0)
GOOD_PARAMETERS = [1.0, .02, 1.0, .02, 1.0, .02, 50.0, 5.0, 220.0, 10.0]


def sha_bytes(value):
    return hashlib.sha256(value).hexdigest()


def write_csv(path, rows, columns):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def event(ordinal):
    return dict(event_ordinal=ordinal,
                source_sha256=sha_bytes(f'SYNTHETIC event {ordinal}'.encode()),
                run=22522, event=1000 + ordinal)


def track(ordinal, track_id, p=100):
    return dict(event_ordinal=ordinal, track_id=track_id,
                x_mm=0,y_mm=0,z_mm=0,px_mev=p, py_mev=0, pz_mev=0)


def hit(ordinal, track_id, hit_id, layer=11, wire=1, residual=0.0, time=5.0):
    return dict(event_ordinal=ordinal, track_id=track_id, hit_id=hit_id,
                layer_code=layer, wire=wire, time_ns=time, residual_mm=residual)


def export_dataset(folder, events, tracks, hits, loo_fits=None, loo_hits=None,
                   observed_retained=None, normal_status=None):
    """Build small CSV fixtures with the same public export column names."""
    folder = Path(folder)
    write_csv(folder / 'events.csv', events,
              ['event_ordinal', 'source_sha256', 'run', 'event'])
    write_csv(folder / 'normal_tracks.csv', tracks,
              ['event_ordinal', 'track_id', 'x_mm','y_mm','z_mm','px_mev', 'py_mev', 'pz_mev'])
    write_csv(folder / 'normal_hits.csv', hits,
              ['event_ordinal', 'track_id', 'hit_id', 'layer_code', 'wire',
               'time_ns', 'residual_mm'])
    if normal_status is None:
        normal_status=[dict(event_ordinal=t['event_ordinal'],track_id=t['track_id'],
                           **{'pass':2},phase='DRIFT_COMPLETE',finite_state='true',
                           finite_residuals='true',retained_count=8,reason='SYNTHETIC completed phase') for t in tracks]
    write_csv(folder/'observed_normal_status.csv',normal_status,
              ['event_ordinal','track_id','pass','phase','retained_count','finite_state','finite_residuals','reason'])
    if loo_fits is not None:
        write_csv(folder / 'loo_fits.csv', loo_fits,
                  ['event_ordinal', 'parent_track_id', 'fit_id', 'omitted_layer_code',
                   'status', 'px_mev', 'py_mev', 'pz_mev'])
    if loo_hits is not None:
        write_csv(folder / 'loo_hits.csv', loo_hits,
                  ['event_ordinal', 'parent_track_id', 'fit_id', 'hit_id',
                   'layer_code', 'status', 'time_ns', 'doca_mm',
                   'predicted_doca_mm', 'normal_residual_mm', 'residual_loo_mm'])
    if observed_retained is not None:
        write_csv(folder / 'observed_retained.csv', observed_retained,
                  ['event_ordinal', 'parent_track_id', 'omitted_layer_code',
                   'layer_code', 'normal_residual_mm', 'loo_residual_mm'])
    return compute.dataset(folder)


class CalibrationContracts(unittest.TestCase):
    def test_native_blend_final_term_has_no_extra_t1(self):
        # At t=0 both logistics are1/2. The official expression gives
        # 2*(1/2)+(1/2)*4*(1/2)+(1/2)*8 =6; inserting extra t1 gives4.
        p = [2, 0, 4, 0, 8, 0, 0, 10, 0, 10]
        self.assertAlmostEqual(calibration.native_t2d(0, p), 6.0, places=13)

    def test_derivative_matches_known_analytic_value_and_finite_difference(self):
        p = [2, 0, 4, 0, 8, 0, 0, 10, 0, 10]
        self.assertAlmostEqual(calibration.native_derivative(0, p), .15, places=13)
        h = 1e-4
        numerical = (calibration.native_t2d(h, p) - calibration.native_t2d(-h, p)) / (2*h)
        self.assertAlmostEqual(calibration.native_derivative(0, p), numerical, places=9)

    def test_stable_logistic_does_not_overflow_at_large_arguments(self):
        self.assertEqual(calibration.logistic(10000), 1.0)
        self.assertEqual(calibration.logistic(-10000), 0.0)

    def test_smooth_increasing_candidate_passes_stated_numerical_gate(self):
        check = calibration.check_curve(GOOD_PARAMETERS, FIT_CONFIG)
        self.assertTrue(check['accepted'], check['reasons'])
        self.assertGreater(check['min_derivative_mm_per_ns'], 0)
        self.assertIn('not an interval-arithmetic proof', check['monotonicity_note'])

    def test_narrow_negative_feature_is_found_between_coarse_grid_points(self):
        # A real0.01mm downward step over1e-5ns is hidden between integer-ns
        # sample points. Transition-centered validation must still reject it.
        p = [1, .02, .99, .02, .99, .02, 100.123456, 1e-5, 250, 10]
        self.assertTrue(all(calibration.native_derivative(t, p) > 0 for t in range(341)))
        self.assertLess(calibration.native_derivative(p[6], p), -100)
        check = calibration.check_curve(p, FIT_CONFIG)
        self.assertFalse(check['accepted'])
        self.assertIn('negative_derivative_on_validation_grid', check['reasons'])

    def test_zero_negative_nonfinite_and_unresolved_widths_are_rejected(self):
        for width in (0.0, -1.0, float('nan'), float('inf')):
            with self.subTest(width=width):
                p = list(GOOD_PARAMETERS)
                p[7] = width
                self.assertFalse(calibration.check_curve(p, FIT_CONFIG)['accepted'])
        p = list(GOOD_PARAMETERS)
        p[9] = 9.0
        self.assertFalse(calibration.check_curve(p, FIT_CONFIG)['accepted'])
        p = list(GOOD_PARAMETERS)
        p[6], p[7] = 100.0, 1e-30
        check = calibration.check_curve(p, FIT_CONFIG)
        self.assertFalse(check['accepted'])
        self.assertIn('transition_width_unresolved_at_floating_precision', check['reasons'])

    def test_valid_zero_prediction_enters_median_and_nonfinite_is_counted(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            rows = [dict(event_ordinal=1, fit_id=1, hit_id=i, status=1,
                         time_ns=5, predicted_doca_mm=value, layer_code=11)
                    for i, value in enumerate((0.0, 2.0, float('nan')), 1)]
            rows.append(dict(rows[0], hit_id=4, status=-1, predicted_doca_mm=1000))
            write_csv(folder/'loo.csv', rows, list(rows[0]))
            receipt = calibration.prepare_medians(folder/'loo.csv', folder/'median.csv', FIT_CONFIG)
            values = calibration.csv_rows(folder/'median.csv')
            self.assertEqual(len(values), 1)
            self.assertEqual(int(values[0]['count']), 2)
            self.assertEqual(float(values[0]['median_mm']), 1.0)
            self.assertEqual(receipt['excluded']['nonfinite'], 1)
            self.assertEqual(receipt['excluded']['unavailable_fit'], 1)

    def test_exact_340ns_enters_final_bin_and_later_time_is_excluded(self):
        with tempfile.TemporaryDirectory() as directory:
            folder=Path(directory)
            rows=[dict(event_ordinal=1,fit_id=1,hit_id=i,status=1,time_ns=t,
                       predicted_doca_mm=value,layer_code=11)
                  for i,(t,value) in enumerate(((0,0),(340,3),(340.0001,999)),1)]
            write_csv(folder/'loo.csv',rows,list(rows[0]))
            receipt=calibration.prepare_medians(folder/'loo.csv',folder/'medians.csv',FIT_CONFIG)
            medians=calibration.csv_rows(folder/'medians.csv')
            self.assertEqual([float(r['time_ns']) for r in medians],[5.0,335.0])
            self.assertEqual([float(r['median_mm']) for r in medians],[0.0,3.0])
            self.assertEqual(receipt['excluded']['outside_time_range'],1)

    def test_overflowing_curve_is_rejected_and_receipt_is_valid_json(self):
        p=list(GOOD_PARAMETERS)
        p[0]=p[1]=p[2]=p[3]=p[4]=p[5]=1e308
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            check=calibration.check_curve(p,FIT_CONFIG)
        self.assertFalse(check['accepted'])
        self.assertIn('nonfinite_curve',check['reasons'])
        json.dumps(check,allow_nan=False)


class ComparisonContracts(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def test_signed_mean_sample_sd_and_rms_are_distinct_and_keep_zero(self):
        s = compute.stats([0, 3, 4, float('nan'), float('inf')])
        self.assertEqual(s['n'], 3)
        self.assertAlmostEqual(s['mean'], 7/3)
        self.assertAlmostEqual(s['sd'], math.sqrt(13/3))
        self.assertAlmostEqual(s['rms'], math.sqrt(25/3))
        self.assertNotEqual(s['sd'], s['rms'])
        signed = compute.stats([-1, 1])
        self.assertEqual(signed['mean'], 0)
        self.assertAlmostEqual(signed['sd'], math.sqrt(2))
        self.assertEqual(signed['rms'], 1)

    def simple_pair(self):
        events = [event(100), event(101)]
        baseline = export_dataset(self.root/'old', events,
            [track(100, 1, 100), track(101, 2, 200)],
            [hit(100, 1, 1, residual=0), hit(100, 1, 2, layer=21, wire=2, residual=2),
             hit(101, 2, 1, layer=31, wire=7, residual=4)])
        candidate = export_dataset(self.root/'new', events,
            [track(100, 19, 110), track(101, 44, 220)],
            [hit(100, 19, 1, residual=0), hit(100, 19, 2, layer=21, wire=2, residual=1),
             hit(101, 44, 1, layer=31, wire=7, residual=2)])
        return baseline, candidate

    def test_event_plus_raw_hit_identity_pairs_and_changed_track_ids_match(self):
        baseline, candidate = self.simple_pair()
        result = compute.summarize(baseline, candidate)
        self.assertEqual(result['paired']['raw_hit_pairs'], 3)
        self.assertEqual(result['paired']['finite_residual_pairs'], 3)
        self.assertEqual(result['paired']['old']['n'], 3)  # true zero included
        self.assertEqual(result['paired']['exact_membership_track_pairs'], 2)
        self.assertAlmostEqual(result['paired']['momentum_change_percent']['mean'], 10.0)
        identifiers = {(r['event_ordinal'], r['old_track_id'], r['new_track_id'])
                       for r in result['_paired_tracks']}
        self.assertEqual(identifiers, {(100, 1, 19), (101, 2, 44)})

    def test_equal_track_id_does_not_pair_different_hit_memberships(self):
        baseline = export_dataset(self.root/'old', [event(1)], [track(1, 7)],
                                  [hit(1, 7, 1), hit(1, 7, 2, layer=21)])
        candidate = export_dataset(self.root/'new', [event(1)], [track(1, 7)],
                                   [hit(1, 7, 1), hit(1, 7, 3, layer=21)])
        result = compute.summarize(baseline, candidate)
        self.assertEqual(result['paired']['exact_membership_track_pairs'], 0)
        self.assertEqual(result['paired']['raw_hit_pairs'], 1)

    def test_source_hash_layer_wire_or_time_change_rejects_pairing(self):
        for kind in ('source_sha256', 'wire', 'time_ns'):
            with self.subTest(kind=kind):
                baseline, candidate = self.simple_pair()
                if kind == 'source_sha256':
                    candidate['events_by_id'][100][kind] = '0'*64
                    expected = 'source identity differs'
                else:
                    candidate['hits_by_id'][(100,1)][kind] = '9'
                    expected = 'raw hit identity differs' if kind == 'wire' else 'Drift time changed'
                with self.assertRaisesRegex(ValueError, expected):
                    compute.summarize(baseline, candidate)

    def test_ambiguous_raw_association_is_counted_but_not_arbitrarily_paired(self):
        baseline = export_dataset(self.root/'old', [event(1)], [track(1, 1), track(1, 2)],
            [hit(1, 1, 1, residual=1), hit(1, 2, 1, residual=9),
             hit(1, 1, 2, layer=21, wire=2, residual=0)])
        candidate = export_dataset(self.root/'new', [event(1)], [track(1, 9)],
            [hit(1, 9, 1, residual=3), hit(1, 9, 2, layer=21, wire=2, residual=0)])
        result = compute.summarize(baseline, candidate)
        self.assertEqual(result['baseline']['associated_hits'], 3)
        self.assertEqual(result['baseline']['ambiguous_raw_hit_identities'], 1)
        self.assertNotIn((1,1), baseline['hits_by_id'])
        self.assertEqual(result['paired']['finite_residual_pairs'], 1)
        self.assertEqual([int(r['hit_id']) for r in result['_paired_hits']], [2])
        self.assertEqual(result['paired']['newly_available_associated_raw_hits'],0)
        self.assertEqual(result['paired']['lost_associated_raw_hits'],0)
        self.assertEqual(result['paired']['newly_uniquely_matchable_raw_hits'],1)

    def test_actual_association_loss_is_separate_from_new_ambiguity(self):
        baseline=export_dataset(self.root/'old',[event(1)],[track(1,1)],
            [hit(1,1,1),hit(1,1,2,layer=21)])
        candidate=export_dataset(self.root/'new',[event(1)],[track(1,9),track(1,10)],
            [hit(1,9,1),hit(1,10,1),hit(1,9,3,layer=21)])
        result=compute.summarize(baseline,candidate)
        self.assertEqual(result['paired']['newly_available_associated_raw_hits'],1)
        self.assertEqual(result['paired']['lost_associated_raw_hits'],1)
        self.assertEqual(result['paired']['newly_uniquely_matchable_raw_hits'],1)
        self.assertEqual(result['paired']['no_longer_uniquely_matchable_raw_hits'],2)
        self.assertEqual(result['candidate']['ambiguous_raw_hit_identities'],1)

    def test_ambiguous_track_membership_is_reported_not_chosen(self):
        old_hits = [hit(1, tid, hid, layer=11 if hid==1 else 21)
                    for tid in (1,2) for hid in (1,2)]
        baseline = export_dataset(self.root/'old', [event(1)], [track(1,1),track(1,2)], old_hits)
        candidate = export_dataset(self.root/'new', [event(1)], [track(1,9)],
            [hit(1,9,1),hit(1,9,2,layer=21)])
        result = compute.summarize(baseline, candidate)
        self.assertEqual(result['paired']['ambiguous_track_memberships'], 1)
        self.assertEqual(result['paired']['exact_membership_track_pairs'], 0)

    def test_true_zero_residual_survives_common_parent_matrix(self):
        fits, omitted, retained = [], [], []
        for i, layer in enumerate(calibration.LAYERS, 1):
            fits.append(dict(event_ordinal=1,parent_track_id=7,fit_id=i,
                omitted_layer_code=layer,status=1,px_mev=100,py_mev=0,pz_mev=0))
            omitted.append(dict(event_ordinal=1,parent_track_id=7,fit_id=i,hit_id=i,
                layer_code=layer,status=1,time_ns=5,doca_mm=1,predicted_doca_mm=1,
                normal_residual_mm=0,residual_loo_mm=0))
            for other in calibration.LAYERS:
                if other != layer:
                    retained.append(dict(event_ordinal=1,parent_track_id=7,
                        omitted_layer_code=layer,layer_code=other,
                        normal_residual_mm=0,loo_residual_mm=0))
        baseline = export_dataset(self.root/'old', [event(1)], [track(1,7)],
            [hit(1,7,i,layer=layer,residual=0)
             for i,layer in enumerate(calibration.LAYERS,1)], fits,omitted,retained)
        summary = compute.summarize(baseline)
        self.assertEqual(summary['baseline']['common_all_eight_successful_parents'],1)
        self.assertEqual(set(summary['common_parent_matrix_counts'].values()), {1})
        for value in summary['common_parent_residual_matrix'].values():
            self.assertEqual(value['normal']['n'],1)
            self.assertEqual(value['normal']['mean'],0)
            self.assertEqual(value['loo']['rms'],0)

    def test_finite_stale_row_without_completed_final_pass_is_not_available(self):
        normal=[track(1,1)];hits=[hit(1,1,1,residual=0)]
        incomplete=[dict(event_ordinal=1,track_id=1,**{'pass':2},phase=phase,
                         retained_count=1,finite_state='true',finite_residuals='true',
                         reason='SYNTHETIC caught before drift completion')
                    for phase in ('STARTED','KF_STATE_SAVED','CAUGHT_EXCEPTION')]
        old=export_dataset(self.root/'old',[event(1)],normal,hits)
        new=export_dataset(self.root/'new',[event(1)],normal,hits,normal_status=incomplete)
        result=compute.summarize(old,new)
        self.assertEqual(result['candidate']['ordinary_tracks'],1)
        self.assertEqual(result['candidate']['associated_hits'],1)
        self.assertEqual(result['candidate']['finite_positive_momentum_tracks'],1)
        self.assertEqual(result['candidate']['completed_normal_tracks'],0)
        self.assertEqual(result['candidate']['normal_tracks_without_verified_completion'],1)
        self.assertEqual(result['candidate']['finite_residuals']['n'],0)
        self.assertEqual(result['paired']['finite_residual_pairs'],0)
        self.assertEqual(result['paired']['exact_membership_track_pairs'],0)

    def test_later_projection_exception_does_not_erase_completed_drift_result(self):
        status=[dict(event_ordinal=1,track_id=1,**{'pass':2},phase=phase,
                     retained_count=1,finite_state='true' if phase=='DRIFT_COMPLETE' else 'false',
                     finite_residuals='true',reason='SYNTHETIC later projection exception' if phase=='CAUGHT_EXCEPTION' else '')
                for phase in ('DRIFT_COMPLETE','CAUGHT_EXCEPTION')]
        old=export_dataset(self.root/'old',[event(1)],[track(1,1)],[hit(1,1,1,residual=0)])
        new=export_dataset(self.root/'new',[event(1)],[track(1,1)],[hit(1,1,1,residual=0)],normal_status=status)
        result=compute.summarize(old,new)
        self.assertEqual(result['candidate']['completed_normal_tracks'],1)
        self.assertEqual(result['paired']['finite_residual_pairs'],1)
        self.assertEqual(result['paired']['exact_membership_track_pairs'],1)

    def test_completion_requires_final_pass_and_finite_stored_state(self):
        for passno,state_flag,z in ((1,'true',0),(2,'false',0),(2,'true',float('nan'))):
            with self.subTest(passno=passno,state_flag=state_flag,z=z):
                status=[dict(event_ordinal=1,track_id=1,**{'pass':passno},phase='DRIFT_COMPLETE',
                             retained_count=1,finite_state=state_flag,finite_residuals='true',reason='SYNTHETIC')]
                data=export_dataset(self.root/'bad',[event(1)],[dict(track(1,1),z_mm=z)],
                                    [hit(1,1,1)],normal_status=status)
                self.assertEqual(len(data['completed_normal_tracks']),0)

    def test_partial_finite_residuals_do_not_discard_valid_residuals(self):
        status=[dict(event_ordinal=1,track_id=1,**{'pass':2},phase='DRIFT_COMPLETE',
                     retained_count=2,finite_state='true',finite_residuals='false',reason='SYNTHETIC partial finite subset')]
        data=export_dataset(self.root/'partial',[event(1)],[track(1,1)],
            [hit(1,1,1,residual=0),hit(1,1,2,layer=21,residual=float('nan'))],normal_status=status)
        summary=compute.summarize(data)
        self.assertEqual(summary['baseline']['completed_normal_tracks'],1)
        self.assertEqual(summary['baseline']['associated_hits'],2)
        self.assertEqual(summary['baseline']['finite_residuals']['n'],1)
        self.assertEqual(summary['baseline']['finite_residuals']['mean'],0)

    def test_missing_completion_export_is_rejected(self):
        export_dataset(self.root/'old',[event(1)],[track(1,1)],[hit(1,1,1)])
        (self.root/'old'/'observed_normal_status.csv').unlink()
        with self.assertRaisesRegex(ValueError,'completion observations are required'):
            compute.dataset(self.root/'old')

    def test_zero_momentum_is_ineligible_but_negative_component_and_zero_residual_are_valid(self):
        tracks=[track(1,1,p=0),track(1,2,p=-100),track(1,3,p=100)]
        hits=[hit(1,i,i,residual=0) for i in (1,2,3)]
        old=export_dataset(self.root/'old',[event(1)],tracks,hits)
        new=export_dataset(self.root/'new',[event(1)],tracks,hits)
        summary=compute.summarize(old,new)
        self.assertEqual(old['completed_normal_tracks'],{(1,2),(1,3)})
        self.assertEqual(summary['baseline']['ordinary_tracks'],3)
        self.assertEqual(summary['baseline']['associated_hits'],3)
        self.assertEqual(summary['baseline']['completed_normal_tracks'],2)
        self.assertEqual(summary['baseline']['finite_residuals']['n'],2)
        self.assertEqual(summary['paired']['finite_residual_pairs'],2)
        self.assertEqual(summary['paired']['exact_membership_track_pairs'],2)
        self.assertEqual(summary['paired']['old']['rms'],0)


class PairDiagnosticContracts(unittest.TestCase):
    def setUp(self):
        self.data=dict(strict_parents={(1,7)},native_pair_probes=[],native_pair_memberships=[])
        self.layers=dict(enumerate(calibration.LAYERS,1))

    def probe(self,omit,clusters,status='OK',parent=7):
        self.data['native_pair_probes'].append(dict(event_ordinal=1,parent_track_id=parent,
            omitted_layer_code=omit,probe_status=status,n_clusters=len(clusters) if status=='OK' else -1))
        for cluster,ids in clusters.items():
            for hit_id in ids:
                self.data['native_pair_memberships'].append(dict(event_ordinal=1,parent_track_id=parent,
                    omitted_layer_code=omit,accepted_cluster_index=cluster,hit_id=hit_id,layer_code=self.layers[hit_id]))

    def test_cluster_memberships_survive_renumbering_and_expose_equal_count_replacements(self):
        self.probe(0,{0:[1,2],1:[3,4],2:[5,6],3:[7,8]})
        self.probe(11,{91:[2],17:[4,3],40:[6,5],22:[8,7]})
        self.probe(21,{10:[1],11:[3,4],12:[5,7],13:[6,8]})
        result=compute.pair_diagnostic(self.data)['by_layer']
        self.assertEqual(result['11']['paired_parents'],1)
        self.assertEqual(result['11']['full_clusters_not_touching_omitted_layer'],3)
        self.assertEqual(result['11']['such_clusters_missing_after_omission'],0)
        self.assertEqual(result['21']['full_parent_clusters']['mean'],4)
        self.assertEqual(result['21']['omitted_parent_clusters']['mean'],4)
        self.assertEqual(result['21']['full_clusters_not_touching_omitted_layer'],3)
        self.assertEqual(result['21']['such_clusters_missing_after_omission'],2)

    def test_failed_and_missing_probes_are_unavailable_not_zero_cluster_successes(self):
        self.probe(0,{0:[1,2],1:[3,4],2:[5,6],3:[7,8]})
        self.probe(11,{})
        self.probe(21,{},status='PROBE_FAILED')
        self.probe(0,{i:[1] for i in range(9)},parent=99)  # outside strict cohort
        self.probe(11,{i:[2] for i in range(7)},parent=99)
        diagnostic=compute.pair_diagnostic(self.data);result=diagnostic['by_layer']
        self.assertEqual(diagnostic['all_failed_probe_cases'],1)
        self.assertEqual(result['11']['paired_parents'],1)
        self.assertEqual(result['11']['omitted_parent_clusters']['mean'],0)
        self.assertEqual(result['11']['such_clusters_missing_after_omission'],3)
        for layer in ('21','22'):
            self.assertEqual(result[layer]['paired_parents'],0)
            self.assertEqual(result[layer]['unavailable_parents'],1)
            self.assertIsNone(result[layer]['omitted_parent_clusters']['mean'])

    def test_duplicate_probe_case_is_rejected(self):
        self.probe(0,{0:[1,2]})
        self.probe(0,{0:[1,2]})
        with self.assertRaisesRegex(ValueError,'Duplicate native pair probe'):
            compute.pair_diagnostic(self.data)


class DriverContracts(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.config = dict(run_root=str(self.root), work_directory='work', repository='repo')
        self.config_path = self.root/'configuration.json'
        self.config_path.write_text(json.dumps(self.config))
        with mock.patch.object(driver, 'package_identity', return_value='SYNTHETIC_PACKAGE_ONLY'):
            self.study = driver.Study(self.config, self.config_path)

    def tearDown(self):
        self.temp.cleanup()

    def quiet_stage(self, name, operation):
        with contextlib.redirect_stdout(io.StringIO()):
            return self.study.stage(name,operation)

    def test_completed_stage_is_reused_only_after_file_verification(self):
        calls=[]
        def operation(folder):
            calls.append(folder)
            (folder/'result.txt').write_text('SYNTHETIC verified output')
        original=self.quiet_stage('Example',operation)
        again=self.quiet_stage('Example',lambda p:self.fail('Completed stage reran'))
        self.assertEqual(original,again)
        self.assertEqual(len(calls),1)
        (original/'result.txt').write_text('SYNTHETIC tampering')
        with self.assertRaisesRegex(RuntimeError,'Completed checkpoint changed'):
            self.quiet_stage('Example',lambda p:self.fail('Tampered stage was used'))

    def test_deleted_completed_file_is_rejected(self):
        original=self.quiet_stage('Example',lambda p:(p/'result.txt').write_text('SYNTHETIC'))
        (original/'result.txt').unlink()
        with self.assertRaisesRegex(RuntimeError,'Completed checkpoint changed'):
            self.quiet_stage('Example',lambda p:self.fail('Missing checkpoint output was used'))

    def test_changed_configuration_cannot_reuse_completed_checkpoint(self):
        self.quiet_stage('Example',lambda p:(p/'result.txt').write_text('SYNTHETIC'))
        changed=dict(self.config,control_events=999)
        with mock.patch.object(driver,'package_identity',return_value='SYNTHETIC_PACKAGE_ONLY'):
            other=driver.Study(changed,self.config_path)
        with self.assertRaisesRegex(RuntimeError,'different code/config'):
            with contextlib.redirect_stdout(io.StringIO()):
                other.stage('Example',lambda p:self.fail('Different configuration was reused'))

    def test_unfinished_stage_is_preserved_and_restarted_in_new_attempt(self):
        def interrupted(folder):
            (folder/'partial.txt').write_text('SYNTHETIC incomplete output')
            raise RuntimeError('Synthetic interruption')
        with self.assertRaisesRegex(RuntimeError,'Synthetic interruption'):
            self.quiet_stage('Example',interrupted)
        base=self.study.work/'stages'/'Example'
        self.assertFalse((base/'COMPLETE.json').exists())
        def clean_restart(folder):
            self.assertFalse((folder/'partial.txt').exists())
            (folder/'result.txt').write_text('SYNTHETIC complete output')
        completed=self.quiet_stage('Example',clean_restart)
        self.assertEqual(completed.name,'attempt_002')
        self.assertEqual((base/'attempt_001'/'partial.txt').read_text(),'SYNTHETIC incomplete output')
        receipt=driver.read(base/'COMPLETE.json')
        self.assertEqual(receipt['attempt'],str(completed))
        self.assertEqual(set(receipt['files']),{'result.txt'})

    def test_status_cli_does_not_create_work_directory(self):
        self.config['work_directory']='never_created/nested_work'
        self.config_path.write_text(json.dumps(self.config))
        before={str(p.relative_to(self.root)) for p in self.root.rglob('*')}
        run=subprocess.run([sys.executable,'-B',str(PACK/'driver.py'),'--status',
                            '--config',str(self.config_path)],cwd=self.root,
                           env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),
                           capture_output=True,text=True,check=False)
        self.assertEqual(run.returncode,0,run.stderr)
        self.assertIn('status: NOT_STARTED',run.stdout)
        self.assertFalse((self.root/'never_created').exists())
        after={str(p.relative_to(self.root)) for p in self.root.rglob('*')}
        self.assertEqual(before,after)

    def test_status_does_not_modify_existing_state(self):
        self.study.work.mkdir(parents=True)
        state=self.study.work/'state.json'
        state.write_text(json.dumps(dict(status='RUNNING',phase='synthetic',pid=123)))
        before=(state.read_bytes(),state.stat().st_mtime_ns)
        with mock.patch.object(driver.subprocess,'Popen',side_effect=AssertionError('Status launched a worker')):
            with contextlib.redirect_stdout(io.StringIO()):driver.status(self.config)
        self.assertEqual(before,(state.read_bytes(),state.stat().st_mtime_ns))

    def prepare_preflight_inputs(self):
        for label,name in (('input','SYNTHETIC_INPUT_NOT_A_HIPO'),
                           ('database','SYNTHETIC_DB_NOT_SQLITE'),
                           ('baseline_table','SYNTHETIC_TABLE_NOT_CCDB')):
            path=self.root/name
            path.write_bytes(('SYNTHETIC '+label).encode())
            self.config[label]=dict(path=name,sha256=driver.digest(path),events=1)
        self.config['source_commit']='synthetic-commit'
        self.study.work.mkdir(parents=True,exist_ok=True)
        out=self.root/'preflight'
        out.mkdir(exist_ok=True)
        return out

    def preflight_with_synthetic_dependencies(self,out,read_function=None):
        with contextlib.ExitStack() as stack:
            stack.enter_context(mock.patch.object(driver.importlib,'import_module',return_value=object()))
            stack.enter_context(mock.patch.object(driver.shutil,'which',return_value='/SYNTHETIC/java'))
            stack.enter_context(mock.patch.object(self.study,'run_process',return_value=0))
            if read_function is not None:
                stack.enter_context(mock.patch.object(driver,'read',side_effect=read_function))
            self.study.preflight(out)

    def test_altered_input_digest_rejects_before_any_real_reconstruction(self):
        out=self.prepare_preflight_inputs()
        (self.root/self.config['input']['path']).write_bytes(b'SYNTHETIC changed input')
        with self.assertRaisesRegex(RuntimeError,'input content differs'):
            self.preflight_with_synthetic_dependencies(out)

    def test_altered_native_source_digest_rejects(self):
        out=self.prepare_preflight_inputs()
        relative='src/SyntheticNative.java'
        source=self.study.repo/relative
        source.parent.mkdir(parents=True)
        source.write_bytes(b'SYNTHETIC ORIGINAL SOURCE')
        expected=driver.digest(source)
        source.write_bytes(b'SYNTHETIC MODIFIED SOURCE')
        real_read=driver.read
        def fixtures(path):
            if Path(path).name=='historical_source_hashes.json':return {relative:expected}
            if Path(path).name=='historical_runtime.json':return {}
            return real_read(path)
        with self.assertRaisesRegex(RuntimeError,'Pinned native source_hashes differs'):
            self.preflight_with_synthetic_dependencies(out,fixtures)

    def test_execute_revalidates_external_table_before_reusing_completed_preflight(self):
        self.prepare_preflight_inputs()
        finished=self.quiet_stage('01_Preflight',lambda p:(p/'receipt.txt').write_text('SYNTHETIC COMPLETED PREFLIGHT'))
        original=(finished/'receipt.txt').read_bytes()
        (self.root/self.config['baseline_table']['path']).write_bytes(b'SYNTHETIC EXTERNAL TABLE CHANGED AFTER CHECKPOINT')
        with mock.patch.object(self.study,'stage',side_effect=AssertionError('A stage was reused before external validation')) as stage:
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError,'baseline_table content differs'):
                    self.study.execute()
            stage.assert_not_called()
        self.assertEqual((finished/'receipt.txt').read_bytes(),original)
        self.assertEqual(driver.read(self.study.state)['status'],'FAILED')

    def test_resume_revalidates_external_source_before_completed_stages(self):
        self.prepare_preflight_inputs()
        self.quiet_stage('01_Preflight',lambda p:(p/'receipt.txt').write_text('SYNTHETIC COMPLETED PREFLIGHT'))
        relative='src/SyntheticNative.java'
        source=self.study.repo/relative
        source.parent.mkdir(parents=True)
        source.write_bytes(b'SYNTHETIC PINNED SOURCE')
        expected=driver.digest(source)
        source.write_bytes(b'SYNTHETIC SOURCE CHANGED AFTER CHECKPOINT')
        real_read=driver.read
        def fixtures(path):
            if Path(path).name=='historical_source_hashes.json':return {relative:expected}
            if Path(path).name=='historical_runtime.json':return {}
            return real_read(path)
        with mock.patch.object(driver,'read',side_effect=fixtures), \
             mock.patch.object(self.study,'stage',side_effect=AssertionError('Stale stages were reused')) as stage:
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(RuntimeError,'Pinned native source_hashes differs'):
                    self.study.execute()
            stage.assert_not_called()

    def test_unpinned_extra_runtime_jar_is_rejected(self):
        self.prepare_preflight_inputs()
        relative='lib/clas/pinned.jar'
        pinned=self.study.runtime/relative
        pinned.parent.mkdir(parents=True)
        pinned.write_bytes(b'SYNTHETIC NOT A REAL JAR')
        (pinned.parent/'unexpected.jar').write_bytes(b'SYNTHETIC UNPINNED JAR')
        real_read=driver.read
        def fixtures(path):
            if Path(path).name=='historical_source_hashes.json':return {}
            if Path(path).name=='historical_runtime.json':return {relative:driver.digest(pinned)}
            return real_read(path)
        with mock.patch.object(driver,'read',side_effect=fixtures):
            with self.assertRaisesRegex(RuntimeError,'Runtime JAR inventory changed'):
                self.study.validate_external_pins()

    def test_helper_rejection_cannot_be_overridden_by_true_native_flags(self):
        self.study.baseline=self.root/'baseline'
        self.study.baseline.mkdir()
        self.study.build=self.root/'build'
        self.config['fit']=dict(FIT_CONFIG)
        self.config['baseline_table']=dict(path='UNREAD_SYNTHETIC_BASELINE.tsv')
        rows=[dict(event_ordinal=1,fit_id=1,hit_id=1,status=1,time_ns=5,
                   predicted_doca_mm=1,layer_code=11)]
        write_csv(self.study.baseline/'loo_hits.csv',rows,list(rows[0]))
        base_layers=[]
        for layer in calibration.LAYERS:
            base_layers.append(dict(layer=layer,native_fit_valid=True,
                status='NATIVE_VALID_REQUIRES_CURVE_QC',
                parameters={name:dict(value=value) for name,value in zip(calibration.PARAMS,GOOD_PARAMETERS)},
                expected_NDF=1,objective_at_returned_parameters_mm2=1))
        for i,(exit_code,all_valid,one_layer_rejected) in enumerate(((2,True,False),(0,False,False),(0,True,True))):
            with self.subTest(exit_code=exit_code,all_valid=all_valid,one_layer_rejected=one_layer_rejected):
                layers=copy.deepcopy(base_layers)
                if one_layer_rejected:layers[0]['status']='FIT_REJECTED'
                result=dict(layers=layers,all_native_fits_valid=all_valid)
                out=self.root/f'fit_case_{i}'
                def synthetic_helper(command,log,**kwargs):
                    driver.save(command[-1],result)
                    return exit_code
                with mock.patch.object(self.study,'jars',return_value=['SYNTHETIC_NOT_A_JAR']), \
                     mock.patch.object(self.study,'run_process',side_effect=synthetic_helper), \
                     mock.patch.object(driver,'check_curve',return_value=dict(accepted=True,reasons=[])):
                    self.study.fit(out)
                self.assertEqual(driver.read(out/'Candidate_Status.json')['status'],'REJECTED')
                self.assertFalse((out/'Candidate_T2D.tsv').exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
