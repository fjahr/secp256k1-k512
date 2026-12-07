/**********************************************************************
 * Distributed under the MIT software license, see the accompanying   *
 * file COPYING or http://www.opensource.org/licenses/mit-license.php.*
 **********************************************************************/

#ifndef SECP256K1_MODULE_MUSIG_MAIN_H
#define SECP256K1_MODULE_MUSIG_MAIN_H

#if SECP256K1_CURVE_BITS != 256
#error "The musig module is not implemented for this curve yet"
#endif

#include "keyagg_impl.h"
#include "session_impl.h"

#endif
