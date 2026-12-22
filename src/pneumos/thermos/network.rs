//! Lumped thermal network energy balance.
//!
//! Combines node heat capacities [J/K], conductive flows [W] and external heat inputs [W] to
//! obtain temperature derivatives [K/s] while preserving energy across internal links.

use prodeodiff::Scalar;

#[derive(Debug)]
struct Link {
    from: usize,      // [-] node index
    to: usize,        // [-] node index
    conductance: f64, // [W/K] thermal link conductance
}

#[derive(Debug)]
pub(super) struct ThermalNetwork<const N: usize> {
    capacity: [f64; N], // [J/K] heat capacities of individual thermal nodes
    links: Vec<Link>,
}

impl<const N: usize> ThermalNetwork<N> {
    /// Create the thermal network with its node heat capacities [J/K] and conductive links [W/K].
    pub(super) fn new(capacity: [f64; N]) -> Self {
        Self {
            capacity,
            links: Vec::new(),
        }
    }

    /// Add a conservative link. A zero conductance represents insulation.
    pub(super) fn connect(&mut self, from: usize, to: usize, conductance: f64) {
        assert!(
            from < N && to < N && from != to,
            "invalid thermal link"
        );
        if conductance > 0.0 {
            self.links.push(Link {
                from,
                to,
                conductance,
            });
        }
    }

    /// Return dT/dt [K/s]. The caller supplies generation and reservoir
    /// powers [W] and chooses how to integrate these rates in time.
    pub(super) fn rates<V: Scalar>(
        &self,
        temperatures: &[V; N], // [K] absolute thermal-node temperatures
        mut power: [V; N],     // [W] positive into each body
    ) -> [V; N] {
        for link in &self.links {
            let transfer = // [W] signed conduction from the receiving link node to the originating node
                V::from_f64(link.conductance) * (temperatures[link.to] - temperatures[link.from]);
            power[link.from] = power[link.from] + transfer;
            power[link.to] = power[link.to] - transfer;
        }
        std::array::from_fn(|i| power[i] / V::from_f64(self.capacity[i]))
    }
}

#[cfg(test)]
mod tests {
    use super::ThermalNetwork;

    /// Regression check: unequal capacities share transfer without creating heat.
    #[test]
    fn unequal_capacities_share_transfer_without_creating_heat() {
        let mut network = ThermalNetwork::new([2.0, 4.0, 8.0]);
        network.connect(0, 1, 3.0);
        network.connect(1, 2, 0.0);

        // 30 W flows from node 1 to node 0. Node 0 also receives 6 W
        // from outside the network and the insulated node receives none.
        let rates = network.rates(&[300.0, 310.0, 350.0], [6.0, 0.0, 0.0]);
        assert_eq!(rates, [18.0, -7.5, 0.0]);
        assert_eq!(
            2.0 * rates[0] + 4.0 * rates[1] + 8.0 * rates[2],
            6.0
        );
    }
}
