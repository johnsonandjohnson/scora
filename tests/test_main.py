"""Unit tests for the main.py workflow entry point"""

import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from main import parse_args, merge_params, flatten_config


class TestFlattenConfig(unittest.TestCase):
    """Test nested config flattening"""

    def test_nested_sections_are_flattened(self):
        config = {
            'method': 'hybrid',
            'mcs_parameters': {'min_cluster_size': 7},
            'performance': {'n_jobs': 4},
        }
        flat = flatten_config(config)
        self.assertEqual(flat['method'], 'hybrid')
        self.assertEqual(flat['min_cluster_size'], 7)
        self.assertEqual(flat['n_jobs'], 4)

    def test_comment_keys_are_skipped(self):
        flat = flatten_config({'_description': 'ignore me', 'method': 'hybrid'})
        self.assertNotIn('_description', flat)
        self.assertEqual(flat['method'], 'hybrid')


class TestParamPrecedence(unittest.TestCase):
    """CLI arguments must take precedence over the --params config file"""

    def setUp(self):
        self._argv = sys.argv
        self.config = {
            'method': 'hierarchical',
            'mcs_parameters': {'min_cluster_size': 5},
            'rgroup_options': {'extract_rgroups': False},
            'performance': {'n_jobs': 8},
        }
        fd, self.config_path = tempfile.mkstemp(suffix='.json')
        with os.fdopen(fd, 'w') as f:
            json.dump(self.config, f)

    def tearDown(self):
        sys.argv = self._argv
        os.unlink(self.config_path)

    def _merge(self, extra_argv):
        sys.argv = ['main.py', '-i', 'in.csv', '-o', 'out/'] + extra_argv
        parser, args = parse_args()
        return merge_params(args, parser)

    def test_config_supplies_values_when_cli_is_absent(self):
        params = self._merge(['--params', self.config_path])
        self.assertEqual(params['method'], 'hierarchical')
        self.assertEqual(params['min_cluster_size'], 5)
        self.assertEqual(params['n_jobs'], 8)
        self.assertFalse(params['extract_rgroups'])

    def test_explicit_cli_value_overrides_config(self):
        params = self._merge([
            '--params', self.config_path, '--method', 'two-stage'
        ])
        self.assertEqual(params['method'], 'two-stage')

    def test_explicit_cli_flag_overrides_config(self):
        params = self._merge([
            '--params', self.config_path, '--extract-rgroups'
        ])
        self.assertTrue(params['extract_rgroups'])

    def test_explicit_numeric_cli_overrides_config(self):
        params = self._merge([
            '--params', self.config_path, '--min-cluster-size', '3'
        ])
        self.assertEqual(params['min_cluster_size'], 3)

    def test_short_option_overrides_config(self):
        params = self._merge(['--params', self.config_path, '-j', '2'])
        self.assertEqual(params['n_jobs'], 2)

    def test_defaults_used_without_config(self):
        params = self._merge([])
        self.assertEqual(params['min_cluster_size'], 5)
        self.assertEqual(params['method'], 'hierarchical')


if __name__ == '__main__':
    unittest.main()
