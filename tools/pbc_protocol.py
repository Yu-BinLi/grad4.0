"""Explicit experiment expectations, shared by submission and result validation."""
import math

DEFAULT = dict(dc=10, sr_step=0.02, min_samples=10000, steps=10,
               seed=1731, evaluation_seed=2718, optimizer='both', lattice_size=4, start_step=0)


def geometry(size):
    if type(size) is not int or size < 4 or size % 2:
        raise ValueError('Expected an even physical lattice size of at least 4')
    terminal, depth = size, 1
    while terminal > 3 and terminal % 2 == 0:
        terminal //= 2
        depth += 1
    if terminal not in (2, 3):
        raise ValueError('TRG must terminate on a 2x2 or 3x3 lattice')
    return {'L': depth, 'BASE': terminal, 'lattice_size': size}


def protocol_config(values=None):
    config = dict(DEFAULT)
    if values is not None:
        unknown = set(values) - set(DEFAULT)
        if unknown:
            raise ValueError('Unknown protocol settings: ' + ', '.join(sorted(unknown)))
        config.update(values)
    for key in ('dc', 'min_samples', 'steps', 'seed', 'evaluation_seed'):
        if type(config[key]) is not int or config[key] < 1:
            raise ValueError(key + ' must be a positive integer')
    if config['min_samples'] < 10000:
        raise ValueError('At least 10000 global observations are required')
    if not math.isfinite(config['sr_step']) or config['sr_step'] <= 0:
        raise ValueError('sr_step must be finite and positive')
    if config['optimizer'] not in ('both', 'sr', 'gradient'):
        raise ValueError('Unknown optimizer selection')
    if config['seed'] == config['evaluation_seed']:
        raise ValueError('Evaluation seed must differ from optimization seed')
    geometry(config['lattice_size'])
    if type(config['start_step']) is not int or config['start_step'] < 0:
        raise ValueError('start_step must be a nonnegative integer')
    return config


def methods(config):
    return ('sr', 'gradient') if config['optimizer'] == 'both' else (config['optimizer'],)


def checkpoint(method, state):
    return ('Tensor_SR' if method == 'sr' else 'tensor') + str(state) + '.dat'


def add_arguments(parser):
    parser.add_argument('--optimizer-only', action='store_true',
                        help='Time consecutive tensor updates and their terminal energy measurement')
    for key in ('dc', 'min_samples', 'steps', 'seed', 'evaluation_seed', 'lattice_size', 'start_step'):
        parser.add_argument('--' + key.replace('_', '-'), type=int, default=DEFAULT[key])
    parser.add_argument('--sr-step', type=float, default=DEFAULT['sr_step'])
    parser.add_argument('--optimizer', choices=('both', 'sr', 'gradient'), default='both')
