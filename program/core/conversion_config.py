"""Load and validate conversion options, and match standard-cell function names."""
import math
from pathlib import Path
import re

import yaml
from m1_spacing import DEFAULT_M1_GAP_NM

FIXED_POLY_ROW = 4.5


class Loader(yaml.SafeLoader):
    def construct_mapping(self, node, deep=False):
        if isinstance(node, yaml.MappingNode):
            seen = set()
            for key_node, _ in node.value:
                key = self.construct_object(key_node, deep=deep)
                if not isinstance(key, str) or key in seen:
                    raise ValueError(f'YAMLのキーが文字列でないか、重複しています。{key!r}')
                seen.add(key)
        return super().construct_mapping(node, deep)


SCHEMA = {
    'grid': ('mode', 'gx_step', 'gy_step'),
    'poly_contact': ('one_per_connection', 'anchor_policy', 'fixed_row',
                     'offset_for_clearance', 'clearance_floor_nm'),
    'wire_pruning': ('remove_dead_ends', 'remove_pin_wires', 'pin_stub_max_grid'),
    'wire_simplification': ('min_segment_grid', 'collinear_tolerance', 'max_offset_nm'),
    'routing': ('min_wire_gap_grid', 'min_m1_gap_nm', 'max_shift_grid', 'record_violations',
                'extra_trunk_rows', 'column_aware_mid_rows', 'simultaneous_rows',
                'row_search_nodes', 'row_search_options',
                'trunk_split_gap_rows', 'trunk_split_min_columns',
                'offset_in_row_solver', 'gate_offset_penalty'),
    'output': ('slayout_dir', 'sft_jsonl_path', 'stats_json_path'),
}


def exact_keys(mapping, keys, where):
    if not isinstance(mapping, dict):
        raise ValueError(f'{where} にはキーと値の対応を指定してください')
    missing = sorted(set(keys) - mapping.keys())
    extra = sorted(mapping.keys() - set(keys))
    if missing or extra:
        raise ValueError(f'{where} のキーを確認してください。不足={missing}, 未対応={extra}')


def number(value, label, strictly_positive=False):
    if type(value) not in (int, float) or not math.isfinite(value) or value < 0 or (strictly_positive and value == 0):
        raise ValueError(f'{label} の値が範囲外です。{value!r}')


def load_config(path):
    path = Path(path).expanduser().resolve()
    try:
        cfg = yaml.load(path.read_text(encoding='utf-8-sig'), Loader=Loader)
    except yaml.YAMLError as err:
        raise ValueError(f'{path} のYAMLを読めません。{err}') from err
    exact_keys(cfg, (*SCHEMA, 'process', 'target_cell_patterns'), 'ルート')
    if cfg['process'] != 'st28':
        raise ValueError('この版で展開できる process は st28 です')
    pats = cfg['target_cell_patterns']
    if not isinstance(pats, list) or not pats or any(not isinstance(v, str) or not v for v in pats):
        raise ValueError('target_cell_patterns は空でない正規表現のリストを指定してください')
    for v in pats:
        try:
            re.compile(v)
        except re.error as err:
            raise ValueError(f'セル名の正規表現 {v!r} が無効です。{err}') from err
    if isinstance(cfg['routing'], dict):
        cfg['routing'].setdefault('min_m1_gap_nm', DEFAULT_M1_GAP_NM)
        # 既定は従来の挙動。省略した設定ファイルもそのまま読める。
        cfg['routing'].setdefault('extra_trunk_rows', [])
        cfg['routing'].setdefault('column_aware_mid_rows', False)
        cfg['routing'].setdefault('simultaneous_rows', False)
        cfg['routing'].setdefault('row_search_nodes', 200000)
        cfg['routing'].setdefault('row_search_options', 64)
        cfg['routing'].setdefault('trunk_split_gap_rows', 2)
        cfg['routing'].setdefault('trunk_split_min_columns', 3)
        cfg['routing'].setdefault('offset_in_row_solver', False)
        cfg['routing'].setdefault('gate_offset_penalty', 0.25)
    if isinstance(cfg['poly_contact'], dict):
        cfg['poly_contact'].setdefault('fixed_row', FIXED_POLY_ROW)
        cfg['poly_contact'].setdefault('offset_for_clearance', False)
        cfg['poly_contact'].setdefault('clearance_floor_nm', DEFAULT_M1_GAP_NM)
    if isinstance(cfg['wire_simplification'], dict):
        cfg['wire_simplification'].setdefault('max_offset_nm', 0)
    for key, fields in SCHEMA.items():
        exact_keys(cfg[key], fields, key)
    if cfg['grid']['mode'] not in ('pitch', 'divisions'):
        raise ValueError('grid.mode は pitch または divisions です')
    for axis in ('gx_step', 'gy_step'):
        value = cfg['grid'][axis]
        number(value, f'grid.{axis}', strictly_positive=True)
        if cfg['grid']['mode'] == 'divisions' and int(value) != value:
            raise ValueError(f'divisions の {axis} は整数の分割数を指定してください')
    if cfg['poly_contact']['anchor_policy'] not in ('centroid', 'first'):
        raise ValueError('anchor_policy は centroid または first です')
    if cfg['poly_contact']['fixed_row'] != FIXED_POLY_ROW:
        raise ValueError('poly_contact.fixed_row は数値の4.5を指定してください')
    for group, option in (('poly_contact','one_per_connection'), ('wire_pruning','remove_dead_ends'),
                          ('wire_pruning','remove_pin_wires'), ('routing','record_violations'),
                          ('poly_contact','offset_for_clearance'),
                          ('routing','offset_in_row_solver'),
                          ('routing','column_aware_mid_rows'), ('routing','simultaneous_rows')):
        if type(cfg[group][option]) is not bool:
            raise ValueError(f'{group}.{option} は true または false を指定してください')
    for group, option in (('wire_pruning','pin_stub_max_grid'), ('wire_simplification','min_segment_grid'),
                          ('wire_simplification','collinear_tolerance'), ('wire_simplification','max_offset_nm'),
                          ('routing','min_wire_gap_grid'),
                          ('routing','min_m1_gap_nm'),
                          ('routing','row_search_nodes'), ('routing','row_search_options'),
                          ('routing','trunk_split_gap_rows'),
                          ('poly_contact','clearance_floor_nm'),
                          ('routing','gate_offset_penalty')):
        number(cfg[group][option], f'{group}.{option}')
    # max_shift_grid: null は「窓を撤廃」を意味する
    if cfg['routing']['max_shift_grid'] is not None:
        number(cfg['routing']['max_shift_grid'], 'routing.max_shift_grid')
    if int(cfg['routing']['trunk_split_min_columns']) < 3:
        raise ValueError('routing.trunk_split_min_columns は3以上です（分岐列が要るため）')
    rows = cfg['routing']['extra_trunk_rows']
    if not isinstance(rows, list) or any(type(v) not in (int, float) for v in rows):
        raise ValueError('routing.extra_trunk_rows は数値のリストを指定してください')
    for v in rows:
        number(v, 'routing.extra_trunk_rows', strictly_positive=True)
        if (float(v) * 4) % 1 != 0:
            raise ValueError(f'routing.extra_trunk_rows は1/4行の倍数で指定してください。{v!r}')
    paths = []
    for key, value in cfg['output'].items():
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f'output.{key} にパスを指定してください')
        absolute = (path.parent / Path(value).expanduser()).resolve()
        if absolute in paths:
            raise ValueError(f'複数の出力先が同じパスになっています。{absolute}')
        paths.append(absolute)
        cfg['output'][key] = str(absolute)
    return cfg


def function_name(cell):
    # sky130_fd_sc_hd__a2111oi_0 -> a2111oi (drive variants stay distinct in the catalog)
    return re.sub(r'_\d+$', '', cell.rsplit('__', 1)[-1])


def targets_for(catalog, config):
    patterns = [re.compile(p) for p in config['target_cell_patterns']]
    return [item for item in catalog if any(p.search(function_name(item['cell'])) for p in patterns)]
