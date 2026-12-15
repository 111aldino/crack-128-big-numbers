"""Factor up to 128 integers below 2^62, as fast as pure Python allows.

Pipeline per number (recursively on cofactors):
  1. strip prime factors < 1000 via one gcd against their primorial,
     extracting only the primes that actually divide the number;
  2. perfect-power check (integer square root, float cube root verified
     exactly) so prime squares/cubes never reach Pollard rho;
  3. deterministic Miller-Rabin: small prime bases below proven
     thresholds, the 7-base set proven for < 2^64 above them;
  4. split off any factor < 10000 with one gcd against primorial(10000);
  5. for the remaining hard composites, interleave Pollard p-1 stages
     (a single C-implemented pow() per stage, exponent = lcm(1..B))
     with a resumable Pollard-Brent rho (batched gcd), so medium
     factors are found by rho and large ones often by p-1 first.
Results are cached, so duplicate inputs cost one factorization.
"""

from math import cbrt, gcd, isqrt
from os import listdir


def _sieve(n):
    bs = bytearray(b"\x01") * (n + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * len(bs[i * i :: i])
    return [i for i in range(n + 1) if bs[i]]


_PRIMES = _sieve(1000)               # 168 primes below 1000
_PRIMORIAL_1000 = 1
for _p in _PRIMES:
    _PRIMORIAL_1000 *= _p

# Mathematical constants, embedded as hex to keep startup near zero:
# primorial(10000); lcm(1..1000); lcm(1..5000)/lcm(1..1000);
# lcm(1..20000)/lcm(1..5000).  The p-1 stages raise the previous
# stage's value to the ratio exponent, reaching lcm(1..B) overall.
_PRIMORIAL_10000 = int.from_bytes(bytes.fromhex("1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166"), "big")
_E1000 = int.from_bytes(bytes.fromhex("3bfd01c99d32f9bf2d7478a137ab39c4e570e9600c1a386143cf5bee514292077e2ca340a92232423c5b7b0e2427b3516a021b0ab4a017e1e72506c07f1cff615d0c48c8de5c25f386cbe1e2813d21eafe9f512ebb987a0b6b33bcfb7c0eb473afd46cebed88592f41b76b8621cacb3f191e5f4c38a974fb911d791d690befc93f8efa7bfbffe5f01a2df53aedb7c4e15e8ae3dcd429d22eb375917a5fe24244405b0a514d0da596270aa98ec86085e894c17a00"), "big")
_E_RATIO_5000 = int.from_bytes(bytes.fromhex("18ad20c990633db90bfc50531f30da9f6ae4bbce90e8856c52ff5268c7b2c810c087957e6169c8e8af0f22b6761b54843bf2cae8f46cace1631bbdb9968a280788fea1991738725d1ba31c0ade8e777fce8a073c2eacdeb0e6cef1ee88782e5ab39871ce6056afd8084b4af6be24ac65d60c577143cebf05eb806a7a42ffb87aa67c3828d999fae2e46d6e800054d1c743a643906a7b43e425da03c7ac8ec864835226275d86b219e064087c8d2931bcb327b045bb3653990e668113de7e3087369f2e5c17df4ae5bff438d6aac1f0a5c2d68315a1f3798992fadf3b44fd7af1cf3c412c8eab0fa239a20031de1a9bdc55061f492eb40e0b55e0b2c0466189d2d0d36f065c2368890861b73bc742db9ab720e9146653189a61465746a9de12996953e428a072e2d281ed603536d3a07f4f37a61962fe9358231f2fa0f6aad1b14fdf906251e9cf82ab957372b18a50e065fb5297aadf1ea4822f043599ecaa3d3d01d1f1f4f7d159a6d23395ba146d016b83a4d8c6fe799df868e2ae2c2042356523ae029018fea91650a05c4f31e27402da8182b36d4d9b97937fb4e920c19d271ec618986a4df3ae619094dfa668bd2c9d7d8970657df4fe00c6e34d21d44f67d4fb39f013f928309134dbb146fc8dc6540d4e802f1604b85cb4c1f6ddd77c54cd35caa93b1e7c21bc373cbf8a74a5e017ec8b84cf46786f93a698cd5448d475af422c046bfded89b26282d5d4613bc21f849b83b2e49ab1ebead15bd0e8a5a0ba355f9ebd21a9e6dc5f3149e83db95450e4432a8c069c4873630a80056707b24930393c447656a402bccd0c47ae796c5dd1a268846e3914bfd91d73c84e7c77e97505a91d595fe5d06077abd1e8fae455e541574f5df9ba418a2c9a6e37bf82973dcdd5f1a51622dec7de4e348dfb8854f2bf1a465a361acc12ddfe07d721901ef1c6b6ef0d705f401de4883375c878ea1a3b5c0a1612710f3906b5b3be40da08998d1c4804a05dbf9bd1474a150f6958"), "big")
_E_RATIO_20000 = int.from_bytes(bytes.fromhex("02cab955fc3af6747a89e1c61c2c0021a24d9c0655c3530b83ebd544359b69f8a81abe730b6d91dfa3699714edb1c4911c88b61455faf6212dc3a133276bd1a269050cc7dda405126fe43e0d4997d2708610c21f86a679c85d3e3f1e48f2d9879128efc5a3f5bb4ea69549177355dd45334e0c2e8147160e3f1d1870893bae4df0b4a92dccddbcc08689e416618f9e4a8eb3f6c63ef44c271d9e806a40af64d229e37509a16e321a0c308d81392587d6c02e8756cf41390244d2ed710518a3541bb96e9a928bab187c3389bc17ea1a425f9a68fc0248d93276f7105b8075bd6ece05f4c0f9c587d6a5cb277aa766c71e3bc74ebb67d77dca3197e3626d5679b494ca1f30d1d51cf1e1b01c266f43e3932dc61e6710bfda8c6642c5cf8efa3b5580861ce47481c97e3479849b5f9dfc8a907245d0d03f4ba6c2d6c390c79e806d93bd36d08bc196f45e038fa546e4e57ba05349927b05ec621388772fa88cef06938a41cc76a93219c171c5fb4627bd7f0f0825b025f0cb4e0719ecaa6c12e1878132ccdb34d62323ab60c8238be9c1418501d3a8165e1833f99ece081e75f757a1c71c2557b255fe0b19136fe778be67cb737adce2c1aea3f300a0091c5d926d26ae1b3f5ba04363662b39382b16a3bcf1ad8ac9150b4da02773ff508ec8a7b42b16f8d6a79395590da799b680ab16b76365c8f0091efe31a2c875a772313af4b94657e3045682a722cbe429b14800af0d384839642d80fabc5cb53d6d72975b53598c0b7c664ac03790069d56a19fff99911996d31e54c9d75b82f0c4cfcd16e307303f0b75c54697688f6659e88a0c64f97315a417f14c20402758f096d98fb09b55e54ef4ed272ab5b47bf1b1067b87c9c95afdd05514c41f2cd72e58a78adcd0b4096c2b15da296fb1aa08fbbf0271e83bed019f03dd2744fb9399ede0783d541d829cd5d4cc63f709dc942e141248f539e24a7c521d11dc6a636776aa73900aa75a648835804beb0a42d946d60b69253321ec54750336b12ab9d8bbc929a89aa723042a7a997d67d101c4791f9e606830db7f6d82e8584305e00d651eaf35a37b3d93f8872de8abf92dfe25040aecac9580ca36d836ad150c27f61d50f215698ce13f5098daa03820e07675e4f61d613bb60abf286638b0896c462eac146dda65b9bad867db80d46d0c14130afe1b9003507c7373815cf7a4f6593c8169a68a6821a6ecebcc090c0890bd1793a89d8c4c26fc00f7ba589e57f4c4eb26bebfca2dd9f5ee576e1abb124e601a33904c4a08cfc5ea6320fe10b8a1826ff3d47a38d76ab5280fa05f8d55eabd2c3a9da2ae4d71b21d8e652f463a125abde2e7f702729a805c3939607c97fd49e97e044cbd9cfd7601dc6bdf12eedaf8c7185e0dd69c3ab249908cf5fe1934fbf64c0248711f7c770d9419a5c66370c40032c0cae3623097a992ea60a09937d5f99fb3c3949216d87bfbcf2378bfa3a7eefbff45183b83ec8f0bbfbc20d5000601af54414441e5f4aeb5ca2353c7053de492b1983ec7beabf678e703231a29006e7e05a5301b5b1d5b5ad6984d0e41515d06ac697173d495b932ac99529aa3590b10ee58170a65adfd535f8e2d7b278d49ebe663ebd275f5344d2fb7766472e7cb81b4745d15ace85b1f2f05323dae81c4211e8f40520c4ef5a3ebdb34f81d0fa67d89c49604da5871c4ec18feffe8a0bd64331a88045fafc26e9caeb3ef9f634aa27a5e005d4dc0f211182c552507726d4a16d864f03dc6b515b7df65b484fa094292a398a029895e65e8984d7eb341bb9d25ff7a5b0fb0c919340e4634b743d028681da47c70e6f94078b9c6ef081e8c7107c64b273477eefd4543ee18f1dc8774aa32355ec8a71c4b77deba2dc0b2411878beb7b493a4aa29ada5f8ee8ac102107677fe0488dde4d865e844f38a8333676972d7172222398933b7f62e63fda86a11813aa54f9bfe47aad54f9cc3c49d9db4ae1849bf6b14fdb9f037f579ca7d00ce979c0bbcae95d9c25b0a2355ff44731a48845d98dbf743288cf3454cad5779c37a20d94df87ce0f02e597d85079a3ef4120fd7ee4357a4e2a43ddca75dbbe1348f299079edd17bc89bc89ae713a8ba5855313f49afd86696ab387dfd5b49434292ce4d99a1f83f6015db038e5b26e493666729b8f3cf008e73cb91cab180492609aa0ee1ae540174c45590ef23e9edc73d808df362ea342e7952c30a55a1b942bb7de5fb38ae278458a73b7f535072eba434b8775023671555dbddfefbfca5b5aba4948b85cc6d3cf73c5517eb2057fdae341c05db08cdb0584ddf0a3186c89ce72a92532d5a3d96111be759dd8ac54aa6c709b987c1e604bea64e6c805d67c4f741c9dd6d5daffb554bf1307d0bdd53040e6c85f76cb0829c801cdc591bb377e0319f33a0fdb3a4d9e0c9dea545435e4eb3d6a1c6b38416874fab3d1c3ecf3eac1e5a76f022b164d688d1c6da30d59ea36bdd8d861e9353fec155f59304e6bf09f60c83953b36163768f5a92d4c16bc3f8a27a18c5a760912e73b9fd01c8b1ee5b3a85e6acd4f71c7962cde6fe48dabc04bc664fb28455ec1826ab01ab886996e22d86fba6033c4b12cbe44335a0c331ecd7424ab50d01c2e1dee41b42b3023834e8338e2f4ddf0e862736b5ae118dd08b8e8267f51fc7acf82f7d7a999376cfb1df7a10db9a54bbfcbcaadadcd4ba4c9cfb13202df5c27c0fbe2966edd22c8e32e193850cb0b970fe33536de093e6838eab85795a446962ce765d2c5416b01652133fe38e4ba62004294f41802c7878c627323c092900410d29e664a7d63fdf92ab1a9f58bea2f7e532f20b71d6e4f63e001d4ed8251a3f94796b7dd3d4ad21f51ea61c1b1ffba7d9d32a23df8c826015fc4fd0bc6e168e76b12b7e80e75313a758c5786b8aed9983c8c0c31f5b6e95436f121cc58c22dcd0f33d5b0edcf228cdb6d438bdf022936fed83dcdfb9a8d698c8ad79525127b696b798ce268d09b294a0ea1089ff498316c1eb9bf04201ea22143be568a6fc0b89b5f71cadf56c7b660eb16a9ed3a99d903c6a02504c4b6b5566666d2c19e3e6a64bcf7dcbfde6ba5e3f173e58c12d6885cc1d8bbd125035dfbbe1282a96ce9f2c0b7dbc66c2fbcf709246bda8a22e033f4e8f09af2edcec8c6fd92fc240eef964de565f403a4cbd255c7f10f72212f28d6431a4646cccd136ac126bc65d43cf7c41de4a01529f7f71c7b85715de2ff63aeaaab6f0a609881a6bba95f20b788a32340596e3cdc4eae74c791a11dda0f56b788dbb1c3fce6b9b2c92c6dfa185cb96641c5d840e9a754ade04181ef72d7b61f9b0fd11c105d02e9805fef0b8bd37f147c8b6e4a2de4f900854d627d830cca15994144e64b94d59717be4004072b739d24c878117e748c304c0468874e67f99c0f4f6f05301c56fe76c64a8b1bbf97ce7dc83dbd77d0d0de2b7928e2849fada6210494e9839a3e1d9afd3ddb76d15440a1e6eeb4ea7ec610054013adb10ac2a04796955122e1289889a3517eb69cfcd4a262923483a1cb9c1b87c766c267563ace671900b88d8005fbc2c2672bc6610b5caee84899de52c16b95291ad3148a8b11cef3b672a802cc333f155ddb36e324b0e4c006ebb82c0fe4efa2120933442416ee48982b3d1b3e714a6d31d214bf401fc47733b65d25abe63ae951d46deb3881795d81c2c15d696abcda1bbc7ab0faecee11594a7ef256a6b257467d07177f240d02a40cacb6b542103aa53e583687e9ad227b04e2435acc2c637f562c052da612baa902c6891cba34d1b6dcb3b4ad6534cf0c"), "big")

_BASES_7 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor < 1000)."""
    if n < 1373653:
        bases = (2, 3)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = _BASES_7
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
            a %= n
            if a == 0:
                continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _brent(n):
    """Pollard-Brent rho as a generator: yields None every ~2048 steps
    so the caller can interleave cheaper attacks, returns a factor."""
    c = 1 + (n % 89)
    while True:
        y = 2
        r = 1
        g = 1
        batches = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > 64:
                    lim = 64
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
                batches += 1
                if batches == 32:
                    batches = 0
                    yield None
            r <<= 1
        if g == n:
            # Backtrack one step at a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _hard_factor(n):
    """Split a composite n with no prime factor < 10000.

    Rho runs first in short bursts: a factor below ~2^22 falls to rho
    for less than one p-1 stage costs.  Between bursts, Pollard p-1
    stages (B=1000, then 5000, then 20000; each one C pow) get their
    chance at the large factors rho would need tens of thousands of
    Python steps for.  If a p-1 stage returns gcd == n, every factor
    was smooth at that bound and earlier stages already failed to
    separate them, so rho simply finishes the job.
    """
    gen = _brent(n)

    def rho_burst(yields):
        for _ in range(yields):
            try:
                next(gen)
            except StopIteration as done:
                return done.value
        return None

    d = rho_burst(1)
    if d is not None:
        return d
    a = pow(2, _E1000, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    if g == 1:
        d = rho_burst(2)
        if d is not None:
            return d
        a = pow(a, _E_RATIO_5000, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == 1:
            d = rho_burst(4)
            if d is not None:
                return d
            a = pow(a, _E_RATIO_20000, n)
            g = gcd(a - 1, n)
            if 1 < g < n:
                return g
    while True:
        try:
            next(gen)
        except StopIteration as done:
            return done.value


_cache = {}


def _factor(n):
    """Sorted tuple of prime factors of n, with multiplicity."""
    hit = _cache.get(n)
    if hit is not None:
        return hit
    out = []
    m = n
    # Strip factors of two in bulk.
    low = m & -m
    if low > 1:
        out.extend([2] * (low.bit_length() - 1))
        m //= low
    if m > 1:
        g = gcd(m, _PRIMORIAL_1000)
        if g > 1:
            for p in _PRIMES:
                if p == 2:
                    continue
                if p * p > g:
                    # No untested prime can divide g twice over: g is
                    # itself the last small prime factor.
                    while m % g == 0:
                        m //= g
                        out.append(g)
                    break
                if g % p == 0:
                    while m % p == 0:
                        m //= p
                        out.append(p)
                    g //= p
                    if g == 1:
                        break
        if m > 1:
            out.extend(_factor_rest(m))
    out.sort()
    result = tuple(out)
    _cache[n] = result
    return result


def _factor_rest(m):
    """Factors of m > 1 with no prime factor < 1000."""
    if m < 1000000:
        return [m]
    r = isqrt(m)
    if r * r == m:
        f = _factor(r)
        return list(f) + list(f)
    r = round(cbrt(m))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == m:
            f = _factor(cand)
            return list(f) + list(f) + list(f)
    if _is_prime(m):
        return [m]
    g = gcd(m, _PRIMORIAL_10000)
    if 1 < g < m:
        return list(_factor(g)) + list(_factor(m // g))
    d = _hard_factor(m)
    return list(_factor(d)) + list(_factor(m // d))


def main():
    name = listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    lines = []
    for tok in data[1 : 1 + count]:
        x = int(tok)
        lines.append(" ".join(map(str, _factor(x))))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open("/output/" + out_name, "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
