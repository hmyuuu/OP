# Sources for PC-90301

## What the card says

- [Listed problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90301) and [public card data](https://openrsi.foundation/openrsi-physics/data/commons/p/4515.json). Select key PC-090301 and field best_known. The first bullet explicitly assigns the strict EB to 3-LEA inclusion to Moravčíková and Ziman. The field's UTF-8 SHA-256 is 35620b0279346e92bf1e0e6e6d1203255e00a79867a7f5e2d1e21dc7c1e78044.
- [Original proposal #2888](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888), opened 18 December 2026. The same assertion appears under Best known result. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888#issuecomment-7839104315) identifies the assigned card number.

## Primary papers

1. **Lenka Moravčíková and Mário Ziman**, [Entanglement-annihilating and entanglement-breaking channels](https://arxiv.org/pdf/1006.2502), J. Phys. A 43, 275306 (2010). [Crossref](https://api.crossref.org/works/10.1088/1751-8113/43/27/275306) dates online publication to 11 June 2010 and print publication to 9 July 2010. [arXiv v1](https://arxiv.org/abs/1006.2502) was submitted 12 June 2010. Pages 7–8, Eqs. (3)–(5), give inclusions. Pages 9–10 give the two-qubit threshold and its comparison with EB. On [page 11](https://arxiv.org/pdf/1006.2502#page=11), inspect Eq. (18) and the paragraph below it. On [page 12](https://arxiv.org/pdf/1006.2502#page=12), compare Eqs. (22) and (23). The strict step in the latter is from 3-LEA to 2-LEA.

2. **Sergey N. Filippov, Tomáš Rybár and Mário Ziman**, [Local two-qubit entanglement-annihilating channels](https://arxiv.org/pdf/1110.3757#page=4), [Phys. Rev. A 85, 012303](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.85.012303), 4 January 2012. [arXiv v1](https://arxiv.org/abs/1110.3757) was submitted 17 October 2011. Section IV, Proposition 2 characterizes 2-LEA for unital qubit channels. Its identical-channel condition involves two factors.

3. **Sergey N. Filippov, Alexey A. Melnikov and Mário Ziman**, [Dissociation and annihilation of multipartite entanglement structure in dissipative quantum dynamics](https://arxiv.org/pdf/1310.4790#page=6), [Phys. Rev. A 88, 062328](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.88.062328), 23 December 2013. [arXiv v2](https://arxiv.org/abs/1310.4790) is dated 26 December 2013. Section VI defines the local channel and identifies EA with full separability. Table I on page 6 gives the sufficient range for all three-qubit inputs. Use the row marked “all”, column EA. Table II deals with global noise. The exact example in the draft is independent of the table's rounded endpoint.

## Matching conventions

The 2010 contraction parameter λ and 2013 retention parameter q both equal 1 − p, where p denotes the card's replacement probability. The same single-qubit channel acts independently on each party. In the three-party test, separability must hold across all three parties simultaneously. In the EB test the reference bypasses the channel.

The optional verifier checks the downloaded PDFs named 1006.2502.pdf, 1110.3757.pdf and 1310.4790.pdf against the SHA-256 digests in the script. Page numbers above refer to those PDFs. The card's checked date is 18 December 2026. All three references predate it. The proposed correction makes no priority claim.
